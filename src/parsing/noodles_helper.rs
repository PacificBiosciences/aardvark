
use anyhow::{Context, anyhow};
use indexmap::IndexMap;
use log::debug;
use noodles::bed::io::reader::Builder as BedBuilder;
use noodles::bed::{io::Reader as BedReader, Record as BedRecord};
use std::io::BufReader;
use std::path::Path;

/// Wrapper function that handles both gzip compressed and uncompressed BED files
/// # Arguments
/// * `filename` - path to the .bed(.gz) file to open
pub fn open_bed_file(filename: &Path) -> anyhow::Result<BedReader<3, BufReader<Box<dyn std::io::Read>>>> {
    open_bed_file_with_inflaters(filename, 0)
}

/// Wrapper function that handles both gzip compressed and uncompressed BED files.
/// # Arguments
/// * `filename` - path to the .bed(.gz) file to open
/// * `inflate_workers` - extra BGZF inflate threads for a compressed file; 0 uses the single-threaded reader
pub fn open_bed_file_with_inflaters(filename: &Path, inflate_workers: usize) -> anyhow::Result<BedReader<3, BufReader<Box<dyn std::io::Read>>>> {
    let is_compressed = match filename.extension() {
        Some(extension) => {
            extension == "gz"
        },
        None => false
    };

    let buf_reader: Box<dyn std::io::Read> = if is_compressed && inflate_workers > 0 {
        let file = std::fs::File::open(filename)
            .with_context(|| format!("Error while loading {filename:?}:"))?;
        let workers = std::num::NonZeroUsize::new(inflate_workers).unwrap();
        let bgzf_reader = noodles::bgzf::io::MultithreadedReader::with_worker_count(workers, file);
        Box::new(bgzf_reader)
    } else if is_compressed {
        #[allow(clippy::default_constructed_unit_structs)]
        let bgzf_reader = noodles::bgzf::io::reader::Builder::default()
            .build_from_path(filename)
            .with_context(|| format!("Error while loading {filename:?}:"))?;
        Box::new(bgzf_reader)
    } else {
        Box::new(std::fs::File::open(filename)?)
    };

    #[allow(clippy::default_constructed_unit_structs)]
    let bed_reader = BedBuilder::<3>::default()
        .build_from_reader(buf_reader);
    Ok(bed_reader)
}

/// A pre-loaded BED file where chromosome order is supported and the intervals are sorted.
pub struct LoadedBed {
    /// Map from chromosome to the sorted 0-based inclusive intervals
    /// COI intervals are stored so they can be directly loaded into a COI tree, if needed.
    chrom_lookup: IndexMap<String, Vec<coitrees::Interval<()>>>
}

impl LoadedBed {
    /// This will load an entire BED file into memory, preserving chromosome order but also sorting any intervals if they are not sorted already.
    /// # Arguments
    /// * `filename` - path to the .bed(.gz) file to open
    pub fn preload_bed_file(filename: &Path) -> anyhow::Result<Self> {
        Self::preload_bed_file_with_inflaters(filename, 0)
    }

    /// This will load an entire BED file into memory, preserving chromosome order but also sorting any intervals if they are not sorted already.
    /// # Arguments
    /// * `filename` - path to the .bed(.gz) file to open
    /// * `inflate_workers` - extra BGZF inflate threads for a compressed file; 0 uses the single-threaded reader
    pub fn preload_bed_file_with_inflaters(filename: &Path, inflate_workers: usize) -> anyhow::Result<Self> {
        // open the file
        debug!("Pre-loading {filename:?}...");
        let mut bed_handle = open_bed_file_with_inflaters(filename, inflate_workers)?;

        // we need to build more regions
        let mut record = BedRecord::<3>::default();
        let mut chrom_lookup: IndexMap<String, Vec<coitrees::Interval<()>>> = Default::default();
        let mut current_chrom_index: usize = 0;
        while bed_handle.read_record(&mut record)? > 0 {
            // BED records are 0-based exclusive end; e.g. [1000, 1100)
            // COI intervals are 0-based inclusive; e.g. [1000, 1099]
            let start = record.feature_start()
                .with_context(|| format!("Error while parsing start for record: {record:?}"))?;
            let end = record.feature_end()
                .unwrap_or(Err(std::io::Error::other("Missing end")))
                .with_context(|| format!("Error while parsing end for record: {record:?}"))?;
            let interval = coitrees::Interval::new(
                start.get() as i32 - 1, end.get() as i32 - 1, ()
            );

            // keep the chromosome index while consecutive records share a name
            let name = record.reference_sequence_name();
            let name_bytes: &[u8] = name.as_ref();
            let index = if chrom_lookup.get_index(current_chrom_index).is_some_and(|(key, _)| key.as_bytes() == name_bytes) {
                current_chrom_index
            } else {
                match chrom_lookup.get_index_of(name) {
                    Some(index) => index,
                    None => chrom_lookup.insert_full(name.to_string(), Vec::new()).0,
                }
            };
            current_chrom_index = index;

            // now add the interval to the chromosome
            chrom_lookup.get_index_mut(index)
                .expect("chromosome index was just resolved")
                .1
                .push(interval);
        }

        // sort all the intervals
        for (chrom, interval_set) in chrom_lookup.iter_mut() {
            let num_entries = interval_set.len();
            if !interval_set.is_sorted_by_key(|i| (i.first, i.last)) {
                debug!("Sorting {num_entries} BED entries for {chrom}...");
                interval_set.sort_by_key(|i| (i.first, i.last));
            } else {
                debug!("Found {num_entries} sorted BED entries for {chrom}.");
            }
        }

        Ok(Self {
            chrom_lookup
        })
    }

    /// Merges overlapping intervals on each chromosome, so that no two intervals share a base.
    /// A shared endpoint is an overlap, and intervals separated by one base stay separate.
    pub fn collapse_overlapping_intervals(&mut self) {
        for (_chrom, interval_set) in self.chrom_lookup.iter_mut() {
            // the intervals are already sorted by (first, last)
            let mut collapsed: Vec<coitrees::Interval<()>> = Vec::with_capacity(interval_set.len());
            for interval in interval_set.iter() {
                match collapsed.last_mut() {
                    Some(previous) if interval.first <= previous.last => {
                        previous.last = previous.last.max(interval.last);
                    },
                    _ => collapsed.push(*interval),
                }
            }
            *interval_set = collapsed;
        }
    }

    /// Get the entry as the specified index, returning both the chromosome (key) and the sorted interval set
    pub fn get_index(&self, index: usize) -> Option<(&String, &Vec<coitrees::Interval<()>>)> {
        self.chrom_lookup.get_index(index)
    }

    /// Consumes the BED and returns the chromosome map in file order.
    pub fn into_chrom_lookup(self) -> IndexMap<String, Vec<coitrees::Interval<()>>> {
        self.chrom_lookup
    }

    // getters
    pub fn chrom_lookup(&self) -> &IndexMap<String, Vec<coitrees::Interval<()>>> {
        &self.chrom_lookup
    }
}

/// This will open a VCF file and retrieve the sample name at the given index
/// # Arguments
/// * `vcf_fn` - the VCF filename to open
/// * `index` - the index of the sample to return; 0 = first sample
pub fn get_vcf_sample_name(vcf_fn: &Path, index: usize) -> anyhow::Result<String> {
    use noodles_util::variant::io::indexed_reader::Builder as VcfBuilder;

    // Open the VCF files
    let mut vcf_reader = VcfBuilder::default()
        .build_from_path(vcf_fn)
        .with_context(|| format!("Error while opening {vcf_fn:?} (or associated index):"))?;

    // get the headers also
    let vcf_header = vcf_reader.read_header()
        .with_context(|| format!("Error while reading header of {vcf_fn:?}:"))?;

    let sample_name = vcf_header.sample_names().get_index(0)
        .ok_or(anyhow!("Sample index {index} does not exist."))?
        .clone();

    Ok(sample_name)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Overlapping and shared-endpoint intervals merge, and intervals one base apart stay separate.
    #[test]
    fn test_collapse_overlapping_intervals() {
        let mut chrom_lookup: IndexMap<String, Vec<coitrees::Interval<()>>> = Default::default();
        chrom_lookup.insert(
            "chr1".to_string(),
            vec![(0, 10), (5, 12), (12, 20), (22, 30), (23, 25)].into_iter()
                .map(|(first, last)| coitrees::Interval::new(first, last, ()))
                .collect()
        );
        let mut bed = LoadedBed { chrom_lookup };
        bed.collapse_overlapping_intervals();

        let collapsed: Vec<(i32, i32)> = bed.get_index(0).unwrap().1.iter()
            .map(|i| (i.first, i.last))
            .collect();
        assert_eq!(collapsed, vec![(0, 20), (22, 30)]);
    }
}

// TODO: we might want some end-to-end tests here eventually, but we are getting identical results atm so I'm less concerned
