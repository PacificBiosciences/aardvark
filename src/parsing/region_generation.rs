
use anyhow::{anyhow, bail, ensure, Context};
use indicatif::ParallelProgressIterator;
use log::{debug, info, trace};
use noodles::core::Region;
use noodles::vcf;
use noodles::vcf::variant::record::samples::keys::key as vcf_key;
use noodles_util::variant::io::IndexedReader as VcfReader;
use noodles_util::variant::io::indexed_reader::Builder as VcfBuilder;
use rust_lib_reference_genome::reference_genome::ReferenceGenome;
use std::collections::{BTreeMap, HashMap, VecDeque};
use std::fs::File;
use std::path::{Path, PathBuf};
use rayon::prelude::*;

use crate::data_types::coordinates::Coordinates;
use crate::data_types::loaded_variant::LoadedVariant;
use crate::data_types::multi_region::MultiRegion;
use crate::data_types::phase_enums::PhasedZygosity;
use crate::data_types::variants::{Variant, VariantType};
use crate::parsing::noodles_helper::LoadedBed;
use crate::util::progress_bar::get_progress_style;

/// Key for per-chromosome data from one input, `(vcf_index, chrom_index)`.
type VcfChromKey = (usize, usize);

/// Longest REF or ALT sequence that is loaded.
/// Alleles longer than this are ignored, and `--hard-max-variant-length` cannot exceed it.
pub const MAX_ALLELE_LENGTH: usize = 1_000_000;

/// Which command the region iterator was built for.
#[derive(Clone, Copy, Debug, PartialEq)]
enum IteratorType {
    /// Pairwise truth-versus-query comparison.
    Compare,
    /// Multi-sample merge.
    Merge,
    /// Pairwise phase comparison.
    PhaseCompare,
}

pub struct RegionIterator {
    /// Tracks the next block index
    next_region_id: u64,
    /// The file paths to all input VCFs
    vcf_paths: Vec<PathBuf>,
    /// Index of the samples in the VCFs
    vcf_sample_index: Vec<usize>,
    /// The current chromosome index
    chrom_index: usize,
    /// Reader for the high confidence BED file
    hc_bed_regions: LoadedBed,
    /// Contains regions we parsed out of the previous HC region
    region_queue: std::collections::VecDeque<MultiRegion>,
    /// Amount of flanks to apply to each variant
    flank_size: usize,
    /// Allows variants to get trimmed, removing extra bases from REF/ALT
    enable_trimming: bool,
    /// If true, each BED interval is one region instead of being split into clusters of nearby variants
    region_per_interval: bool,
    /// When set, (soft_max, hard_max) event-length thresholds. Alleles above hard_max are dropped.
    /// Alleles between soft_max and hard_max are optional.
    variant_length_band: Option<(usize, usize)>,
    /// Tracks the chromosome lengths
    chrom_lengths: HashMap<String, usize>,
    /// Which command built this iterator
    iterator_type: IteratorType,
    /// Lookup from (vcf_index, chrom_index) to the list of variants with phases
    preloaded_variants: Option<BTreeMap<VcfChromKey, Vec<LoadedVariant>>>
}

impl RegionIterator {
    /// Creates a region iterator from the provided input files.
    /// # Arguments
    /// * `truth_vcf_fn` - filepath for the truth VCF, multiple formats supported
    /// * `truth_sample` - sample name to read from in the truth VCF
    /// * `query_vcf_fn` - filepath for the query VCF, multiple formats supported
    /// * `query_sample` - sample name to read from in the query VCF
    /// * `confidence_regions` - filepath for the confidence region BED file
    /// * `reference_genome` - the pre-loaded reference genome dictionary
    /// * `flank_size` - the window to merge variants
    /// * `enable_trimming` - allows variants to get trimmed, removing extra bases from REF/ALT
    /// * `variant_length_band` - optional `(soft_max, hard_max)` event-length thresholds applied to both VCFs
    #[allow(clippy::too_many_arguments)]
    pub fn new_compare_iterator(
        truth_vcf_fn: &Path,
        truth_sample: &str,
        query_vcf_fn: &Path,
        query_sample: &str,
        confidence_regions: &Path,
        reference_genome: &ReferenceGenome,
        flank_size: usize,
        enable_trimming: bool,
        variant_length_band: Option<(usize, usize)>
    ) -> anyhow::Result<Self> {
        // Open the VCF files
        let mut truth_vcf_reader = VcfBuilder::default()
            .build_from_path(truth_vcf_fn)
            .with_context(|| format!("Error while opening {truth_vcf_fn:?} (or associated index):"))?;
        let mut query_vcf_reader = VcfBuilder::default()
            .build_from_path(query_vcf_fn)
            .with_context(|| format!("Error while opening {query_vcf_fn:?} (or associated index):"))?;

        // get the headers also
        let truth_vcf_header = truth_vcf_reader.read_header()
            .with_context(|| format!("Error while reading header of {truth_vcf_fn:?}:"))?;
        let query_vcf_header = query_vcf_reader.read_header()
            .with_context(|| format!("Error while reading header of {query_vcf_fn:?}:"))?;

        // make sure the provided sample names are in the VCF files
        let truth_index = truth_vcf_header.sample_names().get_index_of(truth_sample)
            .ok_or(anyhow!("Sample name {truth_sample:?} was not found in {truth_vcf_fn:?}"))?;
        let query_index = query_vcf_header.sample_names().get_index_of(query_sample)
            .ok_or(anyhow!("Sample name {query_sample:?} was not found in {query_vcf_fn:?}"))?;

        let hc_bed_regions = LoadedBed::preload_bed_file(confidence_regions)?;

        let chrom_lengths = reference_genome.contig_keys().iter()
            .map(|k| (k.clone(), reference_genome.get_full_chromosome(k).len()))
            .collect();

        // TODO: do we want to add a check here verifying non-overlapping intervals?
        //       right now, it does an implicit prune since we send each variant to at most one interval

        // everything opened fine at least
        Ok(Self {
            next_region_id: 0,
            vcf_paths: vec![truth_vcf_fn.to_path_buf(), query_vcf_fn.to_path_buf()],
            vcf_sample_index: vec![truth_index, query_index],
            chrom_index: 0, // start with w/e the first chromosome is
            hc_bed_regions,
            region_queue: Default::default(),
            flank_size,
            enable_trimming,
            region_per_interval: false,
            variant_length_band,
            chrom_lengths,
            iterator_type: IteratorType::Compare,
            preloaded_variants: None
        })
    }

    /// Creates a region iterator from the provided input files.
    /// # Arguments
    /// * `vcf_filenames` - filepath for the input VCFs, multiple formats supported
    /// * `sample_names` - sample name to read from in the provided VCFs
    /// * `confidence_regions` - filepath for the confidence region BED file
    /// * `reference_genome` - the pre-loaded reference genome dictionary
    /// * `flank_size` - the window to merge variants
    /// * `enable_trimming` - allows variants to get trimmed, removing extra bases from REF/ALT
    pub fn new_merge_iterator<P: AsRef<Path> + std::fmt::Debug, S: AsRef<str> + std::fmt::Debug>(
        vcf_filenames: &[P],
        sample_names: &[S],
        confidence_regions: &Path,
        reference_genome: &ReferenceGenome,
        flank_size: usize,
        enable_trimming: bool
    ) -> anyhow::Result<Self> {
        // sanity checks
        ensure!(vcf_filenames.len() == sample_names.len(), "vcf_filenames and sample_names must be equal length");
        ensure!(!vcf_filenames.is_empty(), "Must provide at least 1 VCF to iterate on");

        // Prep our outputs
        let mut vcf_paths = vec![];
        let mut vcf_sample_index = vec![];

        // we want to open each file and do some sanity checks before going into iteration mode
        for (p, s) in vcf_filenames.iter().zip(sample_names.iter()) {
            // open the VCF reader
            let mut vr = VcfBuilder::default()
                .build_from_path(p)
                .with_context(|| format!("Error while opening {p:?} (or associated index):"))?;

            // parse the header
            let vh = vr.read_header()
                .with_context(|| format!("Error while reading header of {p:?}:"))?;

            // make sure we have the sample of interest in the header
            let si = vh.sample_names().get_index_of(s.as_ref())
                .ok_or(anyhow!("Sample name {s:?} was not found in {p:?}"))?;

            // just save the VCF and the index in the VCF
            vcf_paths.push(p.as_ref().to_path_buf());
            vcf_sample_index.push(si);
        }

        let hc_bed_regions = LoadedBed::preload_bed_file(confidence_regions)?;

        let chrom_lengths = reference_genome.contig_keys().iter()
            .map(|k| (k.clone(), reference_genome.get_full_chromosome(k).len()))
            .collect();

        // TODO: do we want to add a check here verifying non-overlapping intervals?
        //       right now, it does an implicit prune since we send each variant to at most one interval

        // everything opened fine at least
        Ok(Self {
            next_region_id: 0,
            vcf_paths,
            vcf_sample_index,
            chrom_index: 0, // start with w/e the first chromosome is
            hc_bed_regions,
            region_queue: Default::default(),
            flank_size,
            enable_trimming,
            region_per_interval: false,
            variant_length_band: None,
            chrom_lengths,
            iterator_type: IteratorType::Merge,
            preloaded_variants: None
        })
    }

    /// Creates a region iterator for phase-compare.
    /// This uses the same loader as compare and does not need a reference genome.
    /// Chromosome names come from the regions BED, which is also the preload span.
    /// Overlapping BED intervals are collapsed, and each remaining interval is one region with phase sets attached.
    /// # Arguments
    /// * `truth_vcf_fn` - filepath for the truth VCF, multiple formats supported
    /// * `truth_sample` - sample name to read from in the truth VCF
    /// * `query_vcf_fn` - filepath for the query VCF, multiple formats supported
    /// * `query_sample` - sample name to read from in the query VCF
    /// * `confidence_regions` - filepath for the confidence region BED file
    /// * `enable_trimming` - allows variants to get trimmed, removing extra bases from REF/ALT
    pub fn new_phase_compare_iterator(
        truth_vcf_fn: &Path,
        truth_sample: &str,
        query_vcf_fn: &Path,
        query_sample: &str,
        confidence_regions: &Path,
        enable_trimming: bool,
    ) -> anyhow::Result<Self> {
        // Open the VCF files
        let mut truth_vcf_reader = VcfBuilder::default()
            .build_from_path(truth_vcf_fn)
            .with_context(|| format!("Error while opening {truth_vcf_fn:?} (or associated index):"))?;
        let mut query_vcf_reader = VcfBuilder::default()
            .build_from_path(query_vcf_fn)
            .with_context(|| format!("Error while opening {query_vcf_fn:?} (or associated index):"))?;

        // get the headers also
        let truth_vcf_header = truth_vcf_reader.read_header()
            .with_context(|| format!("Error while reading header of {truth_vcf_fn:?}:"))?;
        let query_vcf_header = query_vcf_reader.read_header()
            .with_context(|| format!("Error while reading header of {query_vcf_fn:?}:"))?;

        // make sure the provided sample names are in the VCF files
        let truth_index = truth_vcf_header.sample_names().get_index_of(truth_sample)
            .ok_or(anyhow!("Sample name {truth_sample:?} was not found in {truth_vcf_fn:?}"))?;
        let query_index = query_vcf_header.sample_names().get_index_of(query_sample)
            .ok_or(anyhow!("Sample name {query_sample:?} was not found in {query_vcf_fn:?}"))?;

        let mut hc_bed_regions = LoadedBed::preload_bed_file(confidence_regions)?;

        // regions are scored independently, so there cannot be any ambiguity about which one owns a variant
        hc_bed_regions.collapse_overlapping_intervals();

        // preload only checks that each BED chromosome is known; phase-compare has no reference lengths
        let mut chrom_lengths = HashMap::new();
        let mut chrom_index = 0;
        while let Some((chrom, _)) = hc_bed_regions.get_index(chrom_index) {
            chrom_lengths.insert(chrom.clone(), usize::MAX);
            chrom_index += 1;
        }

        // everything opened fine at least
        Ok(Self {
            next_region_id: 0,
            vcf_paths: vec![truth_vcf_fn.to_path_buf(), query_vcf_fn.to_path_buf()],
            vcf_sample_index: vec![truth_index, query_index],
            chrom_index: 0, // start with w/e the first chromosome is
            hc_bed_regions,
            region_queue: Default::default(),
            flank_size: 1,
            enable_trimming,
            region_per_interval: true,
            variant_length_band: None,
            chrom_lengths,
            iterator_type: IteratorType::PhaseCompare,
            preloaded_variants: None
        })
    }

    /// Triggers the region iterator to pre-load all of the variants into memory in parallel.
    /// This is most useful in the typical run, where each chromosome and file can be loaded independently, and then mixed later.
    /// # Errors
    /// * if there are any VCF parsing errors
    /// * if there are any variant/zygosity creation issues
    pub fn preload_all_variants(&mut self) -> anyhow::Result<()> {
        ensure!(self.chrom_index == 0, "Can only call preload if no chromosomes have been parsed");
        ensure!(self.preloaded_variants.is_none(), "Cannot preload variants twice");

        // figure out what the loads are, the key here is (vcf_index, chrom_index)
        let mut load_keys: Vec<VcfChromKey> = vec![];
        let mut full_chrom_regions: Vec<Region> = vec![];
        let mut chrom_index = 0;
        loop {
            // check if there are more chromosomes
            let opt_next_chrom = self.hc_bed_regions.get_index(chrom_index);
            if opt_next_chrom.is_none() {
                break;
            }

            // we have more, add each
            let (chrom, intervals) = opt_next_chrom.unwrap();
            ensure!(self.chrom_lengths.contains_key(chrom), "Chromosome {chrom} was not found in reference genome");

            // add a load entry for each VCF
            for i in 0..self.vcf_paths.len() {
                load_keys.push((i, chrom_index));
            }

            // convert the COI intervals into a noodles interval for the full chromosome span
            let span = full_chrom_span(intervals)?;

            // build the region noodles will recognize
            let chrom_region = Region::new(
                chrom.clone(),
                span
            );
            full_chrom_regions.push(chrom_region);

            // increment so we get the next chromosome in the next loop
            chrom_index += 1;
        }

        // sort them so they are clustered by VCF index
        load_keys.sort();

        // now pre-load all the variants in parallel
        let style = get_progress_style();
        self.preloaded_variants = Some(load_keys.into_par_iter()
            .map(|(vi, chrom_index)| {
                // get the full chrom region
                let full_chrom_region = &full_chrom_regions[chrom_index];

                // open the reader, get the header
                let vcf_path = self.vcf_paths[vi].as_path();
                let mut vcf_reader = VcfBuilder::default()
                    .build_from_path(vcf_path)
                    .with_context(|| format!("Error while opening {vcf_path:?} (or associated index):"))?;
                let vcf_header = vcf_reader.read_header()
                    .with_context(|| format!("Error while reading header of {vcf_path:?}:"))?;

                // we pre-identified the sample index
                let vcf_index = self.vcf_sample_index[vi];

                // load the variants into memory
                match load_variants_in_region(
                    &vcf_header, &mut vcf_reader, vcf_index, full_chrom_region, self.enable_trimming, self.variant_length_band
                ).with_context(|| format!("Error while pre-loading variants from input index {vi} ({vcf_path:?}) in {full_chrom_region}:")) {
                    Ok(v) => Ok(
                        ((vi, chrom_index), v)
                    ),
                    Err(e) => Err(e)
                }
            })
            .progress_with_style(style)
            .collect::<anyhow::Result<_>>()?);

        Ok(())
    }
}

impl Iterator for RegionIterator {
    type Item = anyhow::Result<MultiRegion>;

    /// This iterator works by loading chunks of intervals at a time.
    /// Specifically, it parses all intervals on a chromosome, which is *much* faster because we only do one tabix lookup per chrom.
    fn next(&mut self) -> Option<Self::Item> {
        while self.region_queue.is_empty() {
            let opt_next_chrom = self.hc_bed_regions.get_index(self.chrom_index);
            let (chrom, intervals) = opt_next_chrom?;
            let chrom_length = match self.chrom_lengths.get(chrom) {
                Some(&cl) => cl,
                None => {
                    return Some(Err(anyhow!("Chromosome {chrom} was not found in reference genome")));
                }
            };

            // get the current chromosome index for use now; immediately increment it for the next loop
            let curr_chrom_index = self.chrom_index;
            self.chrom_index += 1;

            let num_input_vcfs = self.vcf_paths.len();

            // convert the COI intervals into a noodles interval for the full chromosome span
            let span = match full_chrom_span(intervals) {
                Ok(span) => span,
                Err(e) => return Some(Err(e)),
            };

            // build the region noodles will recognize
            let full_chrom_region = Region::new(
                chrom.clone(),
                span
            );

            let joint_results: Vec<(usize, Vec<LoadedVariant>)> = if let Some(preloaded_variants) = self.preloaded_variants.as_mut() {
                // we have pre-loaded variants, pop them off of our preloaded Map and into this Vec for sorting
                debug!("Collecting pre-loaded variants in {full_chrom_region}...");
                let mut jr = vec![];
                for vcf_index in 0..self.vcf_paths.len() {
                    jr.push(
                        (vcf_index, preloaded_variants.remove(&(vcf_index, curr_chrom_index)).unwrap())
                    );
                }
                jr
            } else {
                // we did not pre-load, so the variants get loaded in parallel here
                // in general, this is slower because we are only parallelizing by file
                debug!("Loading all variants in {full_chrom_region}...");

                // this is a parallelized variant loading loop
                // we found that we can pass around the VCF file paths, but the VCF readers themselves do not Send
                match self.vcf_paths.par_iter()
                    .enumerate()
                    .map(|(i, vcf_path)| {
                        // open the reader, get the header
                        let mut vcf_reader = VcfBuilder::default()
                            .build_from_path(vcf_path)
                            .with_context(|| format!("Error while opening {vcf_path:?} (or associated index):"))?;
                        let vcf_header = vcf_reader.read_header()
                            .with_context(|| format!("Error while reading header of {vcf_path:?}:"))?;

                        // we pre-identified the sample index
                        let vcf_index = self.vcf_sample_index[i];

                        // load the variants into memory
                        match load_variants_in_region(
                            &vcf_header, &mut vcf_reader, vcf_index, &full_chrom_region, self.enable_trimming, self.variant_length_band
                        ).with_context(|| format!("Error while parsing variants from input #{i} in {full_chrom_region}:")) {
                            Ok(v) => Ok((i, v)),
                            Err(e) => Err(e)
                        }
                    })
                    .collect() {
                        Ok(v) => v,
                        Err(e) => {
                            // translate the error into an option for main
                            return Some(Err(e));
                        }
                    }
            };

            // variants were returned with an associated index, we want to push that onto each variant for sorting
            let mut joint_vec: Vec<(usize, LoadedVariant)> = vec![];
            for (i, pvariants) in joint_results.into_iter() {
                // output the number of variants found while we go
                match self.iterator_type {
                    IteratorType::Compare | IteratorType::PhaseCompare => {
                        if i == 0 {
                            info!("Loaded {} truth variants on {chrom}.", pvariants.len());
                        } else {
                            info!("Loaded {} query variants on {chrom}.", pvariants.len());
                        }
                    },
                    IteratorType::Merge => {
                        info!("Loaded {} variants from input #{i} on {chrom}.", pvariants.len());
                    },
                }

                // extend our joint loop with the vcf index and the loaded variant
                joint_vec.extend(
                    pvariants.into_iter()
                        .map(|loaded| (i, loaded))
                );
            }

            // ...which we sort by position
            joint_vec.sort_by_key(|(_b, loaded)| loaded.variant().position());

            // ... and then convert into groups of variants for problem solving
            // convert to deque and iterate
            let mut joint_deque: VecDeque<(usize, LoadedVariant)> = joint_vec.into();
            for interval in intervals.iter() {
                // TODO: this tracking seems a little messy to me, but I'm not sure we can do it better
                //       maybe we push it into logic inside CompareRegion, something similar to a builder; not sure that's any better
                let mut variants = vec![vec![]; num_input_vcfs];
                let mut window_start = None;
                let mut window_end = None;

                // iterate until we clear out the deque
                while let Some((vcf_index, loaded)) = joint_deque.pop_front() {
                    match get_variant_containment(interval, loaded.variant()) {
                        Containment::Before => {
                            // this variant is BEFORE, so just skip it
                            // no-op
                        },
                        Containment::Contained => {
                            // contained, add it to this tracking set
                            // check if the position of this variant should be within the current block, or if it should start a new one
                            let pos = loaded.variant().position() as usize;
                            if !self.region_per_interval && pos >= window_end.unwrap_or(usize::MAX) {
                                // we need to create a new block, this one is too far away to be included in the current
                                let coordinates = Coordinates::new(
                                    chrom.clone(), window_start.unwrap() as u64, window_end.unwrap() as u64
                                );
                                let cr = match MultiRegion::new(
                                    self.next_region_id, coordinates, variants
                                ) {
                                    Ok(cr) => cr,
                                    Err(e) => return Some(Err(e))
                                };
                                self.region_queue.push_back(cr);
                                self.next_region_id += 1;

                                // now recent all our sentinels also
                                variants = vec![vec![]; num_input_vcfs];
                                window_start = None;
                                // window_end = None;
                            }

                            // now do any updates to the current block (which may be empty/new)
                            if window_start.is_none() {
                                // this must be the first variant, set the window start
                                window_start = Some((loaded.variant().position() as usize).saturating_sub(self.flank_size));
                            }

                            // adjust the end overlaps
                            let ref_len = loaded.variant().ref_len();
                            let var_flank_end = (pos + ref_len + self.flank_size).min(chrom_length);
                            window_end = Some(match window_end {
                                Some(current_end) => current_end.max(var_flank_end), // it is possible that an earlier variant is longer than this one
                                None => var_flank_end
                            });

                            // save the loaded variant
                            variants[vcf_index].push(loaded);
                        },
                        Containment::After => {
                            // this means we reach the end of variants within this interval
                            // we need to put this variant back in front in case the next interval wants it
                            joint_deque.push_front((vcf_index, loaded));
                            break;
                        },
                        Containment::Overlapping => {
                            // we are assuming that the BED regions are non-overlapping
                            // so if it partially overlaps this BED region, then it cannot be used elsewhere
                            // no-op
                        },
                    };
                }

                // check if we have a block to save
                if let (Some(ws), Some(we)) = (window_start, window_end) {
                    // make sure we have a variant also
                    assert!(variants.iter().any(|v| !v.is_empty()));

                    // we need to create a new block, this one is too far away to be included in the current
                    let coordinates = if self.region_per_interval {
                        // interval based regions use the interval bounds instead of the contained variant bounds
                        Coordinates::new(chrom.clone(), interval.first as u64, interval.last as u64 + 1)
                    } else {
                        // compare & merge both use variant-based cluster spans, so use the window bounds
                        Coordinates::new(chrom.clone(), ws as u64, we as u64)
                    };

                    let cr = match MultiRegion::new(
                        self.next_region_id, coordinates, variants
                    ) {
                        Ok(cr) => cr,
                        Err(e) => return Some(Err(e))
                    };
                    self.region_queue.push_back(cr);
                    self.next_region_id += 1;
                } else {
                    // empty interval, nothing to do here
                }
            }

            info!("Found {} segments on {chrom}.", self.region_queue.len());
        }

        // we have something in the queue to pop
        let front_region = self.region_queue.pop_front().unwrap();
        Some(Ok(front_region))
    }
}

/// This will load all variants in a given region into a Deque, order is the same as in the VCF file.
/// Variants are pre-parsed into the `Variant` and `PhasedZygosity` types.
/// # Arguments
/// * `vcf_header` - pre-loaded VCF header from noodles
/// * `vcf_reader` - dynamic typed index VCF reader
/// * `sample_index` - index of the sample in the VCF file, usually 0 in our case
/// * `region` - the full region to load variants from
/// * `enable_trimming` - Allows variants to get trimmed, removing extra bases from REF/ALT
/// * `variant_length_band` - optional `(soft_max, hard_max)` event-length thresholds
pub fn load_variants_in_region(
    vcf_header: &vcf::Header,
    vcf_reader: &mut VcfReader<noodles::bgzf::io::Reader<File>>,
    sample_index: usize,
    region: &Region,
    enable_trimming: bool,
    variant_length_band: Option<(usize, usize)>
) -> anyhow::Result<Vec<LoadedVariant>> {
    // first, check if the sequence name is in the index
    // this is does outside the Err(e) because of borrow checking
    let index = vcf_reader.index();
    let seqname_absent = if let Some(index_header) = index.header() {
        let seq_names = index_header.reference_sequence_names();
        !seq_names.contains(region.name())
    } else {
        false
    };

    // now try to run the query
    let mut ret: Vec<LoadedVariant> = Default::default();
    let query = match vcf_reader.query(vcf_header, region) {
        Ok(q) => q,
        Err(e) => {
            // check if this is an absent sequence name in the tabix index
            if seqname_absent {
                // the index does not have the seq name, so it is likely empty
                trace!("Error while fetching region, likely empty: {e:?}");
                return Ok(Default::default());
            } else {
                // seq name is present, this is likely some other error to propagate upstream
                return Err(e.into());
            }
        }
    };

    // track the last position to help with error messages
    let mut last_pos = None;
    for result in query {
        let record: Box<dyn vcf::variant::Record> = result
            .with_context(|| if let Some(p) = last_pos {
                format!("Error while parsing variant record after: {p:?}")
            } else {
                "Error while parsing first variant record".to_string()
            })?;
        let variants = parse_variant(record.as_ref(), vcf_header, sample_index, enable_trimming, variant_length_band)
            .with_context(|| {
                let chrom = record.reference_sequence_name(vcf_header).unwrap_or("unknown");
                let pos = record.variant_start().and_then(Result::ok);
                format!("Error parsing variants at {chrom}:{pos:?}:")
            })?;

        // update the last position
        last_pos = record.variant_start().and_then(Result::ok);

        // add them to the list
        trace!("\tFound {variants:?}");

        for loaded in variants.into_iter() {
            if is_variant_contained(region, loaded.variant()) {
                ret.push(loaded);
            }
        }
    }

    Ok(ret)
}

/// Reads a sample `PS` value.
/// A missing tag, a missing value, or `"."` is `None`.
/// An integer is returned as `Some`.
/// Anything else is an error.
/// # Arguments
/// * `raw` - the optional `PS` series value from the sample
fn read_phase_set(
    raw: Option<std::io::Result<Option<vcf::variant::record::samples::series::Value<'_>>>>
) -> anyhow::Result<Option<u64>> {
    // no PS tag, so it is missing
    let Some(result) = raw else {
        return Ok(None);
    };

    // try to parse the tag value
    match result? {
        None => Ok(None), // missing value, so it is missing
        Some(vcf::variant::record::samples::series::Value::Integer(n)) => {
            // convert to u64, which is the type we use
            u64::try_from(n)
                .map(Some)
                .with_context(|| format!("PS value {n} is not an integer (u64)"))
        },
        Some(vcf::variant::record::samples::series::Value::String(text)) => {
            // "." is a missing phase set, so it is missing
            if text == "." {
                return Ok(None);
            }

            // try to parse the text as an integer
            text.parse::<u64>()
                .map(Some)
                .with_context(|| format!("PS value {text:?} is not an integer (u64)"))
        },
        Some(other) => bail!("PS value {other:?} is not an integer (u64)"),
    }
}

/// Given a pre-parsed variant record, this will convert it into `LoadedVariant` type, which contains the variant, zygosity, and phase set.
/// Note that this method currently split multi-ALT calls into multiple entries (e.g., 2|1 -> 2|0 and 0|1).
/// # Arguments
/// * `record` - the record to parse
/// * `header` - the VCF header
/// * `sample_index` - index of the sample to pull genotypes from
/// * `enable_trimming` - allows variants to get trimmed, removing extra bases from REF/ALT
/// * `variant_length_band` - optional `(soft_max, hard_max)` event-length thresholds
fn parse_variant(
    record: &dyn vcf::variant::Record,
    header: &vcf::Header,
    sample_index: usize,
    enable_trimming: bool,
    variant_length_band: Option<(usize, usize)>
) -> anyhow::Result<Vec<LoadedVariant>> {
    // variant level column
    let chrom = record.reference_sequence_name(header)?;
    let pos = record.variant_start().ok_or(anyhow!("Missing POS"))??; // 1-based
    let ref_seq = record.reference_bases().iter().collect::<std::io::Result<Vec<u8>>>()?;
    let alternate_bases = record.alternate_bases();
    let alts = alternate_bases.iter().collect::<std::io::Result<Vec<&str>>>()?;

    // sample specific information
    let all_samples = record.samples()?;
    let sample = all_samples.iter().nth(sample_index)
        .ok_or_else(|| anyhow!("Missing sample fields at index {sample_index}"))?;
    let phase_set = read_phase_set(sample.get(header, vcf_key::PHASE_SET))?;
    let gt = match sample.get(header, vcf_key::GENOTYPE).ok_or(anyhow!("Missing GT"))?? {
        Some(vcf::variant::record::samples::series::Value::Genotype(genotype)) => genotype,
        None => {
            // this entry's GT = '.', which is a no-op for us
            return Ok(Default::default());
        },
        Some(other) => bail!("Non-genotype value provided to parse_genotype: {other:?}"),
    };

    trace!("{chrom}\t{pos}\t{ref_seq:?}\t{alts:?}\tGT={gt:?}");

    // parse the genotype
    let genotypes = parse_genotype(gt.as_ref())?;
    
    // go through the genotypes we found and convert them into Variants
    let mut ret = vec![];
    for (alt_index, zygosity) in genotypes.into_iter() {
        if alts[alt_index-1].as_bytes() == b"*" {
            // this is effectively a reference allele
            continue;
        }

        let mut ref_sequence = ref_seq.clone();
        let mut alt_sequence = alts[alt_index-1].as_bytes().to_vec();
        if alt_sequence[0] == b'<' {
            // e.g. <INV>; we need sequence-resolved
            continue;
        }
        let position = (pos.get() - 1) as u64; // convert to 0-based

        // save the raw allele space, which is the maximum length of the two alleles
        // we want this prior to trimming so it matches the original records
        let raw_allele_space = ref_sequence.len().max(alt_sequence.len());

        // trim off any extra bases at the end
        while enable_trimming && ref_sequence.len() > 1 && alt_sequence.len() > 1 && ref_sequence.last().unwrap() == alt_sequence.last().unwrap() {
            assert!(ref_sequence.pop().is_some());
            assert!(alt_sequence.pop().is_some());
        }

        // Safety cap on allele sequence length. The hard max cannot exceed this.
        if ref_sequence.len() > MAX_ALLELE_LENGTH || alt_sequence.len() > MAX_ALLELE_LENGTH {
            debug!("Ignoring variant at {chrom}:{pos} {}>{}", ref_sequence.len(), alt_sequence.len());
            continue;
        }

        let variant_type = get_variant_type(record, header, &ref_sequence, &alt_sequence)?;
        let mut variant = match variant_type {
            VariantType::Snv => Variant::new_snv(0, position, ref_sequence, alt_sequence),
            VariantType::Insertion => Variant::new_insertion(0, position, ref_sequence, alt_sequence),
            VariantType::Deletion => Variant::new_deletion(0, position, ref_sequence, alt_sequence),
            VariantType::Indel => Variant::new_indel(0, position, ref_sequence, alt_sequence),
            VariantType::TrContraction => Variant::new_tr_contraction(0, position, ref_sequence, alt_sequence),
            VariantType::TrExpansion => Variant::new_tr_expansion(0, position, ref_sequence, alt_sequence),
            VariantType::SvDeletion => Variant::new_sv_deletion(0, position, ref_sequence, alt_sequence),
            VariantType::SvInsertion => Variant::new_sv_insertion(0, position, ref_sequence, alt_sequence),
            // here are the ones we explicitly are not supporting at this time
            VariantType::SvBreakend |
            VariantType::SvDuplication => {
                continue;
            },
            // Whenever you add a new VariantType, update `SUPPORTED_VARIANT_TYPES` in waffle_solver.rs
            _ => bail!("No impl for {variant_type:?}")
        }?;

        // set the raw allele space, which was captured prior to trimming
        variant.set_raw_allele_space(raw_allele_space)?;

        if let Some((soft_max, hard_max)) = variant_length_band {
            let event_length = variant.alt_ed()?;
            match classify_allele_length(event_length, soft_max, hard_max) {
                AlleleLengthClass::Dropped => {
                    debug!("Ignoring variant at {chrom}:{pos} with event length {event_length}");
                    continue;
                },
                AlleleLengthClass::Optional => variant.set_optional(),
                AlleleLengthClass::Required => {},
            }
        }

        // save the variant
        ret.push(LoadedVariant::new(variant, zygosity, phase_set));
    }
    Ok(ret)
}

/// Parses the GT field of a record and returns a Vec of ALT allele index with genotype.
/// Multiple returns values are possible if multiple ALTs are part of the genotype.
/// # Arguments
/// * `gt` - the GT field from the record
fn parse_genotype(gt: &(dyn vcf::variant::record::samples::series::value::genotype::Genotype + '_)) -> anyhow::Result<Vec<(usize, PhasedZygosity)>> {
    use vcf::variant::record::samples::series::value::genotype::Phasing;

    let mut ret = vec![];
    let alleles = gt.iter().collect::<std::io::Result<Vec<_>>>()?;

    // figure out the indices
    let (a1, a2) = match alleles.len() {
        // treats hemi-zygous as homozygous
        // TODO: do we want a special hemizygous state? how do we score that?
        1 => (alleles[0].0, alleles[0].0),
        2 => (alleles[0].0, alleles[1].0),
        _ => bail!("allele.len() != [1, 2]: {gt:?}")
    };

    // if it's None ('.'), we treat it as a reference ('0') call
    let i1 = a1.unwrap_or(0);
    let i2 = a2.unwrap_or(0);

    // both have an index set
    if i1 == i2 {
        // homozygous path
        if i1 == 0 {
            // homozygous reference
        } else {
            // homozygous alternate
            ret.push((i1, PhasedZygosity::HomozygousAlternate))
        }
    } else {
        // heterozygous, figure out if they're phased
        let p1 = alleles[0].1;
        let p2 = alleles[1].1;
        let is_phased = p1 == Phasing::Phased || p2 == Phasing::Phased;

        // now build the phase enum for the variant
        let ap1 = if is_phased { PhasedZygosity::PhasedHet10 } else { PhasedZygosity::UnphasedHeterozygous };
        let ap2 = if is_phased { PhasedZygosity::PhasedHet01 } else { PhasedZygosity::UnphasedHeterozygous };

        // save them if non-reference
        if i1 != 0 {
            ret.push((i1, ap1));
        }
        if i2 != 0 {
            ret.push((i2, ap2));
        }
    }
    Ok(ret)
}

/// Given a record, this will extract the type of the variant contained
/// # Arguments
/// * `record` - the original loaded record, which may have additional tags to parse
/// * `header` - the VCF header for the record
/// * `ref_sequence` - the reference sequence, which may be adjusted from what is in the record
/// * `alt_sequence` - the alt sequence, which may be adjusted from what is in the record
fn get_variant_type(record: &dyn vcf::variant::Record, header: &vcf::Header, ref_sequence: &[u8], alt_sequence: &[u8]) -> anyhow::Result<VariantType> {
    use vcf::variant::record::info::field::key as info_key;
    use vcf::variant::record::info::field::Value;

    // check for SVs, some of which are supported
    let info = record.info();
    let opt_sv_type = match info.get(header, info_key::SV_TYPE) {
        None => None,
        Some(result) => result?,
    };
    if let Some(sv_type) = opt_sv_type {
        let vt = match sv_type {
            Value::String(ref s) => match s.as_ref() {
                "BND" => VariantType::SvBreakend,
                "DEL" => VariantType::SvDeletion,
                "DUP" => VariantType::SvDuplication,
                "INS" => VariantType::SvInsertion,
                _ => bail!("Unsupported SVTYPE detected: {sv_type:?}")
            },
            _ => bail!("Unsupported SVTYPE detected: {sv_type:?}")
        };
        return Ok(vt);
    }

    // check for STRs, which are split into TrContraction and TrExpansion base on the length of the REF/ALT sequences
    // this one-line checks for presence of TRID, and that is is not the "." value (i.e., missing)
    let has_trid = info.get(header, "TRID").transpose()?.flatten().is_some();
    let vt = if has_trid {
        if alt_sequence.len() < ref_sequence.len() {
            VariantType::TrContraction
        } else {
            VariantType::TrExpansion
        }
    } else {
        match (ref_sequence.len(), alt_sequence.len()) {
            (0, _) | (_, 0) => bail!("cannot have alleles with 0 length"),
            (1, 1) => VariantType::Snv,
            (1, _) => VariantType::Insertion,
            (_, 1) => VariantType::Deletion,
            (_, _) => VariantType::Indel
        }
    };
    Ok(vt)
}

/// Checks if the given region _fully_ contains the described variant.
/// # Arguments
/// * `region` - a defined BED region
/// * `variant` - the variant to check
fn is_variant_contained(region: &Region, variant: &Variant) -> bool {
    // get the region interval, which is 1-based and convert to 0-based
    let interval = region.interval();
    let zb_start = interval.start().unwrap().get() - 1;
    let zb_end = interval.end().unwrap().get();
    let zb_interval = zb_start..zb_end;

    let variant_start = variant.position() as usize;
    let last_contained_pos = variant_start + variant.ref_len() - 1; // subtract one since this is exclusive range

    // if it contains both the first and last base position, then we're golden
    zb_interval.contains(&variant_start) &&
        zb_interval.contains(&last_contained_pos)
}

enum Containment {
    /// Indicates the variant start is before the region start
    Before,
    /// Indicates the variant is fully contained within the region
    Contained,
    /// Indicates the variant starts inside the region, but ends outside the region
    Overlapping,
    /// Indicates the variant is fully after the region
    After
}

/// Converts sorted 0-based inclusive COI intervals into a 1-based inclusive noodles span.
/// # Arguments
/// * `intervals` - the intervals to convert, sorted and 0-based inclusive
/// # Errors
/// Returns an error when `intervals` is empty or a coordinate is not a valid 1-based position.
/// # Returns
/// A 1-based inclusive noodles span from the first interval start through the last interval end.
fn full_chrom_span(intervals: &[coitrees::Interval<()>]) -> anyhow::Result<std::ops::RangeInclusive<noodles::core::Position>> {
    let first = intervals.first().ok_or_else(|| anyhow!("BED chromosome has no intervals"))?;
    let last = intervals.last().ok_or_else(|| anyhow!("BED chromosome has no intervals"))?;
    let full_start = noodles::core::Position::try_from(first.first as usize + 1)?;
    let full_end = noodles::core::Position::try_from(last.last as usize + 1)?;
    Ok(full_start..=full_end)
}

/// Checks if the given region _fully_ contains the described variant.
/// # Arguments
/// * `interval` - an interval from a BED region
/// * `variant` - the variant to check
fn get_variant_containment(interval: &coitrees::Interval<()>, variant: &Variant) -> Containment {
    // COI intervals are 0-based inclusive, and this check uses an exclusive end
    let zb_start = interval.first as usize;
    let zb_end = interval.last as usize + 1;

    let variant_start = variant.position() as usize;
    let variant_end = variant_start + variant.ref_len();

    if variant_start < zb_start {
        Containment::Before
    } else if variant_start >= zb_end {
        // the start is after the end, so definitely full after
        Containment::After
    } else if variant_end <= zb_end {
        Containment::Contained
    } else {
        Containment::Overlapping
    }
}

/// How an allele is treated once its event length is known.
enum AlleleLengthClass {
    /// At or below the soft max: always scored
    Required,
    /// Between the soft max and the hard max: scored only when it lowers edit distance
    Optional,
    /// Above the hard max: not loaded
    Dropped
}

/// Classifies an allele event length against a soft max and a hard max.
/// # Arguments
/// * `event_length` - edit distance between the REF and ALT sequences
/// * `soft_max` - event length at or below which the allele is required
/// * `hard_max` - event length above which the allele is dropped
fn classify_allele_length(event_length: usize, soft_max: usize, hard_max: usize) -> AlleleLengthClass {
    if event_length > hard_max {
        AlleleLengthClass::Dropped
    } else if event_length > soft_max {
        AlleleLengthClass::Optional
    } else {
        AlleleLengthClass::Required
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An integer PS is kept, including 0, a missing value is None, and a non-integer is rejected.
    #[test]
    fn test_phase_set_integer_or_missing() {
        let integer = |n| read_phase_set(Some(Ok(Some(vcf::variant::record::samples::series::Value::Integer(n)))));
        let text = |s: &str| read_phase_set(Some(Ok(Some(vcf::variant::record::samples::series::Value::String(s.into())))));
        assert_eq!(integer(2473538).unwrap(), Some(2_473_538));
        assert_eq!(integer(0).unwrap(), Some(0));
        assert!(integer(-1).is_err());
        assert_eq!(text(".").unwrap(), None);
        assert_eq!(text("42").unwrap(), Some(42));
        assert_eq!(text("0").unwrap(), Some(0));
        assert!(text("block-a").is_err());
    }

    /// Event length at the soft max is required, between the limits is optional, and above the hard max is dropped.
    #[test]
    fn test_classify_allele_length() {
        let soft_max = 50;
        let hard_max = 100;
        assert!(matches!(classify_allele_length(50, soft_max, hard_max), AlleleLengthClass::Required));
        assert!(matches!(classify_allele_length(51, soft_max, hard_max), AlleleLengthClass::Optional));
        assert!(matches!(classify_allele_length(100, soft_max, hard_max), AlleleLengthClass::Optional));
        assert!(matches!(classify_allele_length(101, soft_max, hard_max), AlleleLengthClass::Dropped));
    }

    /*
    TODO: we likely need to add tests for all the various parsing functions above
    I think this will be easier to just make a mock VCF and then check the results here, we can do this later though; I'm less concerned with that right now
     */
}