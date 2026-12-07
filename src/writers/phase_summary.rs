use anyhow::ensure;
use indexmap::IndexMap;
use serde::Serialize;
use std::fs::File;
use std::io::Write;
use std::path::Path;

use crate::phase_solver::PhaseScore;
use crate::writers::shared_header::create_generic_header;

/// One row of the phase-compare summary.
#[derive(Serialize)]
struct PhaseSummaryRow {
    /// User-provided label copied onto the row.
    compare_label: String,
    /// Chromosome name, or `ALL`.
    region_label: String,

    /// F1 score, the harmonic mean of recall and precision.
    metric_f1: Option<f64>,
    /// Recall, `truth_tp / (truth_tp + truth_fn)`.
    metric_recall: Option<f64>,
    /// Precision, `query_tp / (query_tp + query_fp)`.
    metric_precision: Option<f64>,

    /// Every state change, `switches + 2 * flips`.
    switchflips: u64,
    /// State changes left after pairing flips from the left of each run.
    switches: u64,
    /// Runs of two state changes that enclose one variant.
    flips: u64,

    // everything below here is basically supporting information for the primary metrics above
    /// Truth variants that entered the window pass, `truth_tp + truth_fn`.
    truth_total: u64,
    /// Truth variants counted as true positives.
    truth_tp: u64,
    /// Truth variants counted as false negatives.
    truth_fn: u64,
    /// Query variants that entered the window pass, `query_tp + query_fp`.
    query_total: u64,
    /// Query variants counted as true positives.
    query_tp: u64,
    /// Query variants counted as false positives.
    query_fp: u64,
}

/// One row of the debug summary, the standard columns plus variant accounting.
#[derive(Serialize)]
struct PhaseSummaryExtendedRow {
    /// User-provided label copied onto the row.
    compare_label: String,
    /// Chromosome name, or `ALL`.
    region_label: String,

    /// F1 score, the harmonic mean of recall and precision.
    metric_f1: Option<f64>,
    /// Recall, `truth_tp / (truth_tp + truth_fn)`.
    metric_recall: Option<f64>,
    /// Precision, `query_tp / (query_tp + query_fp)`.
    metric_precision: Option<f64>,

    /// Every state change, `switches + 2 * flips`.
    switchflips: u64,
    /// State changes left after pairing flips from the left of each run.
    switches: u64,
    /// Runs of two state changes that enclose one variant.
    flips: u64,

    /// Truth variants that entered the window pass, `truth_tp + truth_fn`.
    truth_total: u64,
    /// Truth variants counted as true positives.
    truth_tp: u64,
    /// Truth variants counted as false negatives.
    truth_fn: u64,
    /// Query variants that entered the window pass, `query_tp + query_fp`.
    query_total: u64,
    /// Query variants counted as true positives.
    query_tp: u64,
    /// Query variants counted as false positives.
    query_fp: u64,

    /// Truth variants passed into the join.
    truth_loaded: u64,
    /// Query variants passed into the join.
    query_loaded: u64,
    /// Truth variants with no allele match in the query.
    truth_unmatched: u64,
    /// Query variants with no allele match in the truth.
    query_unmatched: u64,
    /// Matched truth and query variants that are both homozygous.
    dropped_both_homozygous: u64,
    /// Matched variants where the truth is heterozygous and the query is homozygous.
    truth_het_query_hom: u64,
    /// Matched variants where the truth is homozygous and the query is heterozygous.
    truth_hom_query_het: u64,
    /// Matched heterozygous variants whose truth genotype is not phased.
    truth_unphased: u64,
    /// Truth variants from a matched heterozygous pair with a phased truth genotype.
    /// These enter the window pass.
    scored: u64,
    /// Query variants from a scored pair with a phased query genotype.
    scored_query_phased: u64,
    /// Query variants from a scored pair with an unphased query genotype.
    /// These are always false negatives.
    scored_query_unphased: u64,
}

impl PhaseSummaryRow {
    /// Builds a row from a region label and that region's score.
    /// # Arguments
    /// * `compare_label` - user-provided label copied onto the row
    /// * `region_label` - chromosome name, or `ALL`
    /// * `score` - account, pair metrics, and switch counts for the region
    fn new(compare_label: String, region_label: String, score: &PhaseScore) -> Self {
        let metrics = score.metrics();
        let switches = score.switches();
        Self {
            compare_label,
            region_label,
            metric_f1: metrics.f1(),
            metric_recall: metrics.recall(),
            metric_precision: metrics.precision(),
            truth_total: metrics.truth_tp + metrics.truth_fn,
            truth_tp: metrics.truth_tp,
            truth_fn: metrics.truth_fn,
            query_total: metrics.query_tp + metrics.query_fp,
            query_tp: metrics.query_tp,
            query_fp: metrics.query_fp,
            switches: switches.switches(),
            flips: switches.flips(),
            switchflips: switches.switchflips(),
        }
    }
}

impl PhaseSummaryExtendedRow {
    /// Builds an extended row from a region label and that region's score.
    /// # Arguments
    /// * `compare_label` - user-provided label copied onto the row
    /// * `region_label` - chromosome name, or `ALL`
    /// * `score` - account, pair metrics, and switch counts for the region
    fn new(compare_label: String, region_label: String, score: &PhaseScore) -> Self {
        let account = score.account();
        let summary = PhaseSummaryRow::new(compare_label, region_label, score);
        Self {
            compare_label: summary.compare_label,
            region_label: summary.region_label,
            metric_f1: summary.metric_f1,
            metric_recall: summary.metric_recall,
            metric_precision: summary.metric_precision,
            switchflips: summary.switchflips,
            switches: summary.switches,
            flips: summary.flips,
            truth_total: summary.truth_total,
            truth_tp: summary.truth_tp,
            truth_fn: summary.truth_fn,
            query_total: summary.query_total,
            query_tp: summary.query_tp,
            query_fp: summary.query_fp,
            truth_loaded: account.truth_loaded(),
            query_loaded: account.query_loaded(),
            truth_unmatched: account.truth_unmatched(),
            query_unmatched: account.query_unmatched(),
            dropped_both_homozygous: account.dropped_both_homozygous(),
            truth_het_query_hom: account.truth_het_query_hom(),
            truth_hom_query_het: account.truth_hom_query_het(),
            truth_unphased: account.truth_unphased(),
            scored: account.scored(),
            scored_query_phased: account.scored_query_phased(),
            scored_query_unphased: account.scored_query_unphased(),
        }
    }
}

/// Writes one summary row per chromosome and a final `ALL` row.
pub struct PhaseSummaryWriter {
    /// User-provided label copied onto each row.
    compare_label: String,
}

impl PhaseSummaryWriter {
    /// Creates a writer that copies `compare_label` onto each row.
    /// # Arguments
    /// * `compare_label` - user-provided label copied onto each row
    pub fn new(compare_label: String) -> Self {
        Self { compare_label }
    }

    /// Writes the parameter rows, one row per chromosome, and an `ALL` row summed from them.
    /// # Arguments
    /// * `chromosomes` - per-chromosome totals in output order
    /// * `filename` - output path, tab-separated
    /// # Errors
    /// * if the file cannot be created
    /// * if a chromosome's variant buckets do not add up
    pub fn write(&self, chromosomes: &IndexMap<String, PhaseScore>, filename: &Path) -> anyhow::Result<()> {
        self.write_with(chromosomes, filename, PhaseSummaryRow::new)
    }

    /// Writes the summary columns plus the variant-accounting columns.
    /// # Arguments
    /// * `chromosomes` - per-chromosome totals in output order
    /// * `filename` - output path, tab-separated
    /// # Errors
    /// * if the file cannot be created
    /// * if a chromosome's variant buckets do not add up
    pub fn write_extended(&self, chromosomes: &IndexMap<String, PhaseScore>, filename: &Path) -> anyhow::Result<()> {
        self.write_with(chromosomes, filename, PhaseSummaryExtendedRow::new)
    }

    /// Writes the shared header, one row per chromosome, and an `ALL` row.
    /// # Arguments
    /// * `chromosomes` - per-chromosome totals in output order
    /// * `filename` - output path, tab-separated
    /// * `make_row` - builds one output row from a label and a score
    /// # Errors
    /// * if the file cannot be created
    /// * if a chromosome's variant buckets do not add up
    fn write_with<T: Serialize>(
        &self,
        chromosomes: &IndexMap<String, PhaseScore>,
        filename: &Path,
        make_row: impl Fn(String, String, &PhaseScore) -> T,
    ) -> anyhow::Result<()> {
        // create a base writer and add the shared header
        let mut file = File::create(filename)?;
        file.write_all(create_generic_header().as_bytes())?;
        file.write_all(b"\n")?;
        file.flush()?;

        // create the CSV writer
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(file);

        // write the chromosome rows and total them
        let mut all_score = PhaseScore::default();
        for (region_label, score) in chromosomes {
            ensure!(score.account().identities_hold(), "phase accounting does not add up for {region_label}");
            writer.serialize(make_row(self.compare_label.clone(), region_label.clone(), score))?;
            all_score += score;
        }

        // write the final row
        writer.serialize(make_row(self.compare_label.clone(), "ALL".to_string(), &all_score))?;
        writer.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data_types::summary_metrics::SummaryMetrics;
    use crate::phase_solver::{PhaseAccount, PhaseSwitches};

    /// A zero true-positive count writes F1 as zero, the file starts with the three parameter rows, and the score columns lead the table.
    #[test]
    fn test_zero_rates_write_zero_f1() {
        let metrics = SummaryMetrics::new(0, 2, 0, 1);
        assert_eq!(metrics.f1(), Some(0.0));

        let path = std::env::temp_dir().join(format!("phase_summary_f1_guard_{}.tsv", std::process::id()));
        let writer = PhaseSummaryWriter::new("phase-compare".to_string());
        let mut chromosomes = IndexMap::new();
        chromosomes.insert("chr1".to_string(), PhaseScore::new(PhaseAccount::default(), metrics, PhaseSwitches::default()));
        writer.write(&chromosomes, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        let mut lines = text.lines();
        assert!(lines.next().unwrap().starts_with("##aardvark_version="));
        assert!(lines.next().unwrap().starts_with("##datetime="));
        assert!(lines.next().unwrap().starts_with("##command="));
        let header = lines.next().unwrap();
        let columns: Vec<&str> = header.split('\t').collect();
        assert_eq!(
            columns,
            [
                "compare_label", "region_label",
                "metric_f1", "metric_recall", "metric_precision",
                "switchflips", "switches", "flips",
                "truth_total", "truth_tp", "truth_fn",
                "query_total", "query_tp", "query_fp",
            ]
        );
        assert!(!columns.contains(&"truth_loaded"));
        let f1_index = columns.iter().position(|column| *column == "metric_f1").unwrap();
        let mut rows = 0;
        for row in lines {
            assert_eq!(row.split('\t').nth(f1_index).unwrap(), "0.0");
            rows += 1;
        }
        assert_eq!(rows, 2);
    }

    /// The ALL row reports switchflips as switches plus twice the flips.
    #[test]
    fn test_all_row_switchflips_is_switches_plus_twice_flips() {
        let path = std::env::temp_dir().join(format!("phase_summary_switches_{}.tsv", std::process::id()));
        let writer = PhaseSummaryWriter::new("phase-compare".to_string());
        let mut chromosomes = IndexMap::new();
        chromosomes.insert("chr1".to_string(), PhaseScore::new(PhaseAccount::default(), SummaryMetrics::default(), PhaseSwitches::new(1, 1, Vec::new())));
        chromosomes.insert("chr2".to_string(), PhaseScore::new(PhaseAccount::default(), SummaryMetrics::default(), PhaseSwitches::new(0, 2, Vec::new())));
        writer.write(&chromosomes, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        let mut lines = text.lines();
        let header = lines.nth(3).unwrap();
        let columns: Vec<&str> = header.split('\t').collect();
        let switches = columns.iter().position(|column| *column == "switches").unwrap();
        let flips = columns.iter().position(|column| *column == "flips").unwrap();
        let switchflips = columns.iter().position(|column| *column == "switchflips").unwrap();
        let all = lines.last().unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(all[switches], "1");
        assert_eq!(all[flips], "3");
        assert_eq!(all[switchflips], "7");
    }

    /// The extended summary keeps the standard columns and appends the variant-accounting columns.
    #[test]
    fn test_extended_summary_appends_variant_accounting() {
        let path = std::env::temp_dir().join(format!("phase_summary_extended_{}.tsv", std::process::id()));
        let writer = PhaseSummaryWriter::new("phase-compare".to_string());
        let mut chromosomes = IndexMap::new();
        chromosomes.insert("chr1".to_string(), PhaseScore::new(PhaseAccount::default(), SummaryMetrics::default(), PhaseSwitches::default()));
        writer.write_extended(&chromosomes, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        let header = text.lines().nth(3).unwrap();
        let columns: Vec<&str> = header.split('\t').collect();
        assert_eq!(
            &columns[..14],
            [
                "compare_label", "region_label",
                "metric_f1", "metric_recall", "metric_precision",
                "switchflips", "switches", "flips",
                "truth_total", "truth_tp", "truth_fn",
                "query_total", "query_tp", "query_fp",
            ].as_slice()
        );
        assert_eq!(
            &columns[14..],
            [
                "truth_loaded", "query_loaded", "truth_unmatched", "query_unmatched",
                "dropped_both_homozygous", "truth_het_query_hom", "truth_hom_query_het", "truth_unphased",
                "scored", "scored_query_phased", "scored_query_unphased",
            ].as_slice()
        );
    }
}
