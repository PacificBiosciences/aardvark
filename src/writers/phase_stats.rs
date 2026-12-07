
use std::fs::File;
use std::io::Write;
use std::path::Path;

use log::warn;
use serde::Serialize;

use crate::data_types::block_stats::{GenotypeCounts, mean_length, ng50};
use crate::data_types::switch_index::SwitchIndex;
use crate::parsing::vcf_block_stats::VcfBlockStats;
use crate::phase_solver::SwitchEvent;
use crate::writers::shared_header::create_generic_header;

/// One row of the phase-compare statistics file.
#[derive(Serialize)]
struct PhaseStatsRow {
    /// User-provided label copied onto the row.
    compare_label: String,
    /// Chromosome name, or `ALL`.
    region_label: String,
    /// Phased heterozygous entries.
    het_phased: u64,
    /// Heterozygous entries whose genotype is not phased.
    het_unphased: u64,
    /// Homozygous entries.
    hom: u64,
    /// Phase blocks, including singletons.
    blocks: u64,
    /// Blocks that contain one phased heterozygous entry.
    singleton_blocks: u64,
    /// NG50 of the block lengths. Blank when the genome length is missing.
    ng50: Option<u64>,
    /// Mean block length in bases, rounded to the nearest base.
    mean_block_length: Option<u64>,
    /// NG50 of the blocks after they are split at switch events. Blank when the genome length is missing.
    ngc50: Option<u64>,
    /// Mean length of the split pieces, rounded to the nearest base.
    mean_correct_block_length: Option<u64>,
}

impl PhaseStatsRow {
    /// Builds one statistics row from block lengths and the split piece lengths.
    /// # Arguments
    /// * `compare_label` - user-provided label copied onto the row
    /// * `region_label` - chromosome name, or `ALL`
    /// * `counts` - heterozygous and homozygous counts for the row
    /// * `block_lengths` - block lengths in bases
    /// * `piece_lengths` - lengths after splitting at switch events
    /// * `singleton_blocks` - blocks that contain one phased heterozygous entry
    /// * `genome` - genome size in bases, or `None` when NG50 cannot be computed
    fn new(
        compare_label: String,
        region_label: String,
        counts: &GenotypeCounts,
        block_lengths: &[u64],
        piece_lengths: &[u64],
        singleton_blocks: u64,
        genome: Option<u64>,
    ) -> Self {
        // NG50 and NGC50 share the helper and stay blank when the length is missing
        let block_ng50 = genome.map(|size| ng50(block_lengths, size));
        let corrected_ng50 = genome.map(|size| ng50(piece_lengths, size));
        Self {
            compare_label,
            region_label,
            het_phased: counts.het_phased(),
            het_unphased: counts.het_unphased(),
            hom: counts.hom(),
            blocks: block_lengths.len() as u64,
            singleton_blocks,
            ng50: block_ng50,
            mean_block_length: mean_length(block_lengths),
            ngc50: corrected_ng50,
            mean_correct_block_length: mean_length(piece_lengths),
        }
    }
}

/// Writes one statistics row per query chromosome and a final `ALL` row.
pub struct PhaseStatsWriter {
    /// User-provided label copied onto each row.
    compare_label: String,
}

impl PhaseStatsWriter {
    /// Creates a writer that copies `compare_label` onto each row.
    /// # Arguments
    /// * `compare_label` - user-provided label copied onto each row
    pub fn new(compare_label: String) -> Self {
        Self { compare_label }
    }

    /// Writes the parameter rows, one row per query chromosome, and an `ALL` row.
    /// NG50 for a chromosome uses that contig's header length.
    /// The `ALL` row uses the sum of every query header contig length.
    /// A chromosome that has a block but no header length leaves NG50 and NGC50 blank.
    /// # Arguments
    /// * `vcf_block_stats` - block statistics and header contig lengths
    /// * `events` - switch events from the solver, in any order
    /// * `filename` - output path, tab-separated
    /// # Errors
    /// * if the file cannot be created or written
    /// * if two switch edges inside one block overlap
    pub fn write(&self, vcf_block_stats: &VcfBlockStats, events: &[SwitchEvent], filename: &Path) -> anyhow::Result<()> {
        // index the switch events so each block can query the ones inside it
        let switches = SwitchIndex::new(events)?;

        // create a base writer and add the shared header
        let mut file = File::create(filename)?;
        file.write_all(create_generic_header().as_bytes())?;
        file.write_all(b"\n")?;
        file.flush()?;
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(file);

        // one row per chromosome; the ALL row sums genotype counts and concatenates block lengths
        let mut all_counts = GenotypeCounts::default();
        let mut all_block_lengths = Vec::new();
        let mut all_piece_lengths = Vec::new();
        let mut all_singletons = 0u64;
        let mut missing_block_length = false;
        for (region_label, stats) in vcf_block_stats.block_stats() {
            // get the various stats we need for the row
            let block_lengths = stats.block_lengths();
            let piece_lengths = stats.split_at_switches(region_label, &switches)?;
            let length = vcf_block_stats.contig_lengths().get(region_label).copied().flatten();
            let genome = if stats.block_count() > 0 && length.is_none() {
                warn!("Chromosome {region_label} has phase blocks but no length in the query VCF header, so NG50 and NGC50 are blank");
                missing_block_length = true;
                None
            } else {
                length
            };
            let counts = stats.genotype_counts();

            // write the row
            writer.serialize(PhaseStatsRow::new(
                self.compare_label.clone(),
                region_label.clone(),
                &counts,
                &block_lengths,
                &piece_lengths,
                stats.singleton_count(),
                genome,
            ))?;

            // update the ALL fields for writing afterwards
            all_counts += counts;
            all_block_lengths.extend(block_lengths);
            all_piece_lengths.extend(piece_lengths);
            all_singletons += stats.singleton_count();
        }

        // the ALL genome is every header contig, and it stays blank when a block has no length
        let all_genome = if missing_block_length {
            None
        } else {
            Some(vcf_block_stats.contig_lengths().values().copied().flatten().sum())
        };

        // write the ALL row and flush everything out
        writer.serialize(PhaseStatsRow::new(
            self.compare_label.clone(),
            "ALL".to_string(),
            &all_counts,
            &all_block_lengths,
            &all_piece_lengths,
            all_singletons,
            all_genome,
        ))?;
        writer.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use indexmap::IndexMap;

    use crate::data_types::block_stats::BlockStats;
    use crate::data_types::loaded_variant::LoadedVariant;
    use crate::data_types::phase_enums::PhasedZygosity;
    use crate::data_types::variants::Variant;
    use crate::phase_solver::SwitchType;

    /// Builds a heterozygous SNV with the given zygosity and phase set.
    /// # Arguments
    /// * `position` - 0-based position
    /// * `zygosity` - genotype zygosity
    /// * `phase_set` - phase-set id, or `None` when the record had none
    fn het(position: u64, zygosity: PhasedZygosity, phase_set: Option<u64>) -> LoadedVariant {
        LoadedVariant::new(Variant::new_snv(0, position, b"A".to_vec(), b"C".to_vec()).unwrap(), zygosity, phase_set)
    }

    /// The file starts with the shared header, the columns follow the statistics order, and the ALL row uses every contig length.
    #[test]
    fn test_stats_columns_and_all_row() {
        let mut chr1 = BlockStats::default();
        chr1.add_variant(&het(0, PhasedZygosity::PhasedHet01, Some(1)));
        chr1.add_variant(&het(20, PhasedZygosity::PhasedHet01, Some(1)));
        chr1.add_variant(&het(4, PhasedZygosity::UnphasedHeterozygous, None));
        chr1.add_variant(&het(4, PhasedZygosity::HomozygousAlternate, None));
        let mut chr2 = BlockStats::default();
        chr2.add_variant(&het(0, PhasedZygosity::PhasedHet10, Some(2)));
        chr2.add_variant(&het(14, PhasedZygosity::PhasedHet10, Some(2)));

        let mut block_stats = IndexMap::new();
        block_stats.insert("chr1".to_string(), chr1);
        block_stats.insert("chr2".to_string(), chr2);
        let mut contig_lengths = IndexMap::new();
        contig_lengths.insert("chr1".to_string(), Some(40));
        contig_lengths.insert("chr2".to_string(), Some(10));
        contig_lengths.insert("decoy".to_string(), Some(40));
        let vcf_block_stats = VcfBlockStats::from_block_stats(block_stats, contig_lengths);
        let events = vec![SwitchEvent::new("chr1", 0, 21, SwitchType::Switch)];

        let path = std::env::temp_dir().join(format!("phase_stats_{}.tsv", std::process::id()));
        PhaseStatsWriter::new("phase-compare".to_string()).write(&vcf_block_stats, &events, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        let mut lines = text.lines();
        assert!(lines.next().unwrap().starts_with("##aardvark_version="));
        assert!(lines.next().unwrap().starts_with("##datetime="));
        assert!(lines.next().unwrap().starts_with("##command="));
        assert_eq!(
            lines.next().unwrap(),
            "compare_label\tregion_label\thet_phased\thet_unphased\thom\tblocks\tsingleton_blocks\tng50\tmean_block_length\tngc50\tmean_correct_block_length"
        );
        assert_eq!(lines.next().unwrap(), "phase-compare\tchr1\t2\t1\t1\t1\t0\t21\t21\t0\t1");
        assert_eq!(lines.next().unwrap(), "phase-compare\tchr2\t2\t0\t0\t1\t0\t15\t15\t15\t15");
        assert_eq!(lines.next().unwrap(), "phase-compare\tALL\t4\t1\t1\t2\t0\t0\t18\t0\t6");
        assert!(lines.next().is_none());
    }

    /// A chromosome with a block and no header length leaves NG50 and NGC50 blank, including on the ALL row.
    #[test]
    fn test_missing_length_leaves_ng50_blank() {
        let mut chr1 = BlockStats::default();
        chr1.add_variant(&het(5, PhasedZygosity::PhasedHet01, Some(1)));
        let mut block_stats = IndexMap::new();
        block_stats.insert("chr1".to_string(), chr1);
        let mut contig_lengths = IndexMap::new();
        contig_lengths.insert("chr1".to_string(), None);
        let vcf_block_stats = VcfBlockStats::from_block_stats(block_stats, contig_lengths);

        let path = std::env::temp_dir().join(format!("phase_stats_missing_{}.tsv", std::process::id()));
        PhaseStatsWriter::new("phase-compare".to_string()).write(&vcf_block_stats, &[], &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        let mut lines = text.lines();
        let _ = lines.nth(3);
        assert_eq!(lines.next().unwrap(), "phase-compare\tchr1\t1\t0\t0\t1\t1\t\t1\t\t1");
        assert_eq!(lines.next().unwrap(), "phase-compare\tALL\t1\t0\t0\t1\t1\t\t1\t\t1");
    }
}
