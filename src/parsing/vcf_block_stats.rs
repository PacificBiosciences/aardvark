
use anyhow::{anyhow, Context};
use indexmap::IndexMap;
use indicatif::ParallelProgressIterator;
use log::warn;
use noodles::core::Region;
use noodles_util::variant::io::indexed_reader::Builder as VcfBuilder;
use rayon::prelude::*;
use std::path::Path;

use crate::data_types::block_stats::BlockStats;
use crate::parsing::region_generation::load_variants_in_region;
use crate::util::progress_bar::get_progress_style;

/// Block statistics loaded from a VCF, with the header contig lengths.
pub struct VcfBlockStats {
    /// One entry per query chromosome that has variants, in header order.
    block_stats: IndexMap<String, BlockStats>,
    /// Every query header contig and its length, in header order.
    contig_lengths: IndexMap<String, Option<u64>>,
}

impl VcfBlockStats {
    /// Loads block statistics from a VCF.
    /// Each header contig is read in parallel, with no truth set and no regions BED.
    /// The same alleles are dropped as in phase scoring: `*`, symbolic alleles, and alleles over 1 Mbp.
    /// A VCF with no `##contig` lines warns and returns empty statistics.
    /// A header contig with no length warns and lists those chromosomes.
    /// # Arguments
    /// * `query_vcf_fn` - filepath for the query VCF
    /// * `query_sample` - sample name to read from in the query VCF
    /// * `enable_trimming` - allows variants to get trimmed, removing extra bases from REF/ALT
    /// # Errors
    /// * if the query VCF or its index cannot be read
    /// * if the sample name is not in the query VCF
    /// * if a variant record cannot be parsed
    pub fn load_vcf(
        query_vcf_fn: &Path,
        query_sample: &str,
        enable_trimming: bool,
    ) -> anyhow::Result<Self> {
        // open the query once to read the header contig list and the sample index
        let mut vcf_reader = VcfBuilder::default()
            .build_from_path(query_vcf_fn)
            .with_context(|| format!("Error while opening {query_vcf_fn:?} (or associated index):"))?;
        let vcf_header = vcf_reader.read_header()
            .with_context(|| format!("Error while reading header of {query_vcf_fn:?}:"))?;
        let sample_index = vcf_header.sample_names().get_index_of(query_sample)
            .ok_or(anyhow!("Sample name {query_sample:?} was not found in {query_vcf_fn:?}"))?;
        let contig_lengths: IndexMap<String, Option<u64>> = vcf_header.contigs().iter()
            .map(|(name, contig)| (name.clone(), contig.length().map(|len| len as u64)))
            .collect();

        // a header with no contig lines leaves the statistics file with only a zero ALL row
        if contig_lengths.is_empty() {
            warn!("Query VCF {query_vcf_fn:?} has no ##contig lines, so phase block statistics have no per-chromosome rows");
        }

        // header contigs declared without a length
        let missing_lengths: Vec<&str> = contig_lengths.iter()
            .filter(|(_name, length)| length.is_none())
            .map(|(name, _length)| name.as_str())
            .collect();
        if !missing_lengths.is_empty() {
            let missing_lengths = missing_lengths.join(", ");
            warn!("Query VCF {query_vcf_fn:?} is missing a contig length for {missing_lengths}");
        }

        let jobs: Vec<(String, Option<u64>)> = contig_lengths.iter()
            .map(|(name, length)| (name.clone(), *length))
            .collect();

        // each contig is loaded on its own, in header order
        let style = get_progress_style();
        let loaded = jobs.into_par_iter()
            .progress_with_style(style)
            .map(|(chrom, length)| {
                load_contig_block_stats(query_vcf_fn, sample_index, enable_trimming, &chrom, length)
                    .map(|stats| stats.map(|stats| (chrom, stats)))
            })
            .collect::<anyhow::Result<Vec<_>>>()?;

        // keep contigs that produced variants, still in header order
        let mut block_stats = IndexMap::new();
        for (chrom, stats) in loaded.into_iter().flatten() {
            block_stats.insert(chrom, stats);
        }
        Ok(Self { block_stats, contig_lengths })
    }

    // getters
    pub fn block_stats(&self) -> &IndexMap<String, BlockStats> { &self.block_stats }
    pub fn contig_lengths(&self) -> &IndexMap<String, Option<u64>> { &self.contig_lengths }
}

#[cfg(test)]
impl VcfBlockStats {
    /// Builds statistics from per-chromosome block stats without reading a VCF.
    /// # Arguments
    /// * `block_stats` - one entry per query chromosome that has variants, in header order
    /// * `contig_lengths` - every query header contig and its length, in header order
    pub fn from_block_stats(block_stats: IndexMap<String, BlockStats>, contig_lengths: IndexMap<String, Option<u64>>) -> Self {
        Self { block_stats, contig_lengths }
    }
}

/// Loads one query contig into block statistics.
/// A contig with no loaded variants returns `None`.
/// # Arguments
/// * `vcf_path` - filepath for the query VCF
/// * `sample_index` - index of the sample in the query VCF
/// * `enable_trimming` - allows variants to get trimmed, removing extra bases from REF/ALT
/// * `chrom` - contig name from the query header
/// * `length` - contig length from the query header, when the header has one
/// # Errors
/// * if the query VCF or its index cannot be read
/// * if a variant record cannot be parsed
fn load_contig_block_stats(
    vcf_path: &Path,
    sample_index: usize,
    enable_trimming: bool,
    chrom: &str,
    length: Option<u64>,
) -> anyhow::Result<Option<BlockStats>> {
    // a declared length of 0 has no bases to load
    let end = match length {
        Some(0) => return Ok(None),
        Some(len) => {
            let len = usize::try_from(len)
                .with_context(|| format!("Contig {chrom} length {len} does not fit a position"))?;
            noodles::core::Position::try_from(len)
                .with_context(|| format!("Contig {chrom} length {len} is not a valid position"))?
        },
        None => noodles::core::Position::MAX,
    };
    let region = Region::new(chrom, noodles::core::Position::MIN..=end);

    // open a reader for this contig and parse it the same way the scorer does
    let mut vcf_reader = VcfBuilder::default()
        .build_from_path(vcf_path)
        .with_context(|| format!("Error while opening {vcf_path:?} (or associated index):"))?;
    let vcf_header = vcf_reader.read_header()
        .with_context(|| format!("Error while reading header of {vcf_path:?}:"))?;
    let variants = load_variants_in_region(&vcf_header, &mut vcf_reader, sample_index, &region, enable_trimming, None)
        .with_context(|| format!("Error while loading query phase blocks on {chrom}"))?;
    if variants.is_empty() {
        return Ok(None);
    }

    // count every loaded entry into this chromosome's blocks
    let mut stats = BlockStats::default();
    for variant in &variants {
        stats.add_variant(variant);
    }
    Ok(Some(stats))
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;

    /// The loader keeps header contig lengths, drops `*` and symbolic alleles, and counts each chromosome on its own.
    #[test]
    fn test_load_vcf_counts_blocks_per_chromosome() {
        // load the fixture and first match the chromosome lengths
        let vcf_fn = Path::new("test_data/vcf_block_stats/query.vcf.gz");
        let loaded = VcfBlockStats::load_vcf(vcf_fn, "sample1", true).unwrap();
        assert_eq!(
            loaded.contig_lengths().iter().map(|(name, length)| (name.as_str(), *length)).collect::<Vec<_>>(),
            vec![("chr1", Some(100)), ("chr2", Some(40)), ("empty", Some(10)), ("decoy", Some(0)), ("nolength", None)]
        );

        // check the block stats that are present
        assert_eq!(loaded.block_stats().keys().map(String::as_str).collect::<Vec<_>>(), vec!["chr1", "chr2"]);

        // check the block stats for chr1
        let chr1 = loaded.block_stats().get("chr1").unwrap();
        assert_eq!(chr1.het_phased(), 3);
        assert_eq!(chr1.het_unphased(), 1);
        assert_eq!(chr1.hom(), 1);
        assert_eq!(chr1.block_count(), 2);
        assert_eq!(chr1.singleton_count(), 1);
        assert_eq!(chr1.block_lengths(), vec![11, 1]);

        // check the block stats for chr2
        let chr2 = loaded.block_stats().get("chr2").unwrap();
        assert_eq!(chr2.het_phased(), 2);
        assert_eq!(chr2.block_count(), 1);
        assert_eq!(chr2.block_lengths(), vec![15]);
    }

    /// A query VCF with no `##contig` lines warns and returns empty statistics, ignoring variants in the body.
    #[test]
    fn test_load_vcf_warns_when_header_has_no_contigs() {
        let vcf_fn = Path::new("test_data/vcf_block_stats/no_contigs.vcf.gz");
        let loaded = VcfBlockStats::load_vcf(vcf_fn, "sample1", true).unwrap();
        assert!(loaded.contig_lengths().is_empty());
        assert!(loaded.block_stats().is_empty());
    }
}
