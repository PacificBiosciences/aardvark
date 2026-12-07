
use clap::Args;
use log::info;
use serde::Serialize;
use std::path::PathBuf;

use crate::cli::core::{check_required_filename, AFTER_HELP, FULL_VERSION};
use crate::parsing::noodles_helper::get_vcf_sample_name;
use crate::phase_solver::DEFAULT_MAX_WINDOW_LENGTH;

#[derive(Args, Clone, Default, Serialize)]
#[clap(author, about,
    after_help = &**AFTER_HELP
)]
pub struct PhaseCompareSettings {
    #[clap(default_value = "")]
    #[clap(hide = true)]
    aardvark_version: String,

    /// Truth variant call file (VCF)
    #[clap(required = true)]
    #[clap(short = 't')]
    #[clap(long = "truth-vcf")]
    #[clap(value_name = "VCF")]
    #[clap(help_heading = Some("Input/Output"))]
    pub truth_vcf_filename: PathBuf,

    /// Query variant call file (VCF)
    #[clap(required = true)]
    #[clap(short = 'q')]
    #[clap(long = "query-vcf")]
    #[clap(value_name = "VCF")]
    #[clap(help_heading = Some("Input/Output"))]
    pub query_vcf_filename: PathBuf,

    /// Confidence regions (BED)
    #[clap(required = true)]
    #[clap(short = 'b')]
    #[clap(long = "regions")]
    #[clap(value_name = "BED")]
    #[clap(help_heading = Some("Input/Output"))]
    pub regions: PathBuf,

    /// Output directory containing the phase summary
    #[clap(required = true)]
    #[clap(short = 'o')]
    #[clap(long = "output-dir")]
    #[clap(value_name = "DIR")]
    #[clap(help_heading = Some("Input/Output"))]
    pub output_folder: PathBuf,

    /// Optional output debug folder
    #[clap(long = "output-debug")]
    #[clap(value_name = "DIR")]
    #[clap(help_heading = Some("Input/Output"))]
    pub debug_folder: Option<PathBuf>,

    /// Optional comparison label for the summary output
    #[clap(long = "compare-label")]
    #[clap(value_name = "LABEL")]
    #[clap(help_heading = Some("Input/Output"))]
    #[clap(default_value = "phase-compare")]
    pub compare_label: String,

    /// The sample name to use in the truth VCF [default: first sample]
    #[clap(long = "truth-sample")]
    #[clap(value_name = "SAMPLE")]
    #[clap(help_heading = Some("Input/Output"))]
    #[clap(default_value = "", hide_default_value = true)]
    pub truth_sample: String,

    /// The sample name to use in the query VCF [default: first sample]
    #[clap(long = "query-sample")]
    #[clap(value_name = "SAMPLE")]
    #[clap(help_heading = Some("Input/Output"))]
    #[clap(default_value = "", hide_default_value = true)]
    pub query_sample: String,

    /// Disables variant trimming, which may have a negative impact on allele matching
    #[clap(long = "disable-variant-trimming")]
    #[clap(help_heading = Some("Variant parsing"))]
    pub disable_variant_trimming: bool,

    /// Maximum distance between a pair of variants included in the phase score
    #[clap(long = "max-window-length")]
    #[clap(value_name = "BP")]
    #[clap(help_heading = Some("Phase parameters"))]
    #[clap(default_value_t = DEFAULT_MAX_WINDOW_LENGTH)]
    pub max_window_length: u64,

    /// Lets a phase pair cross from one confidence interval into the next.
    #[clap(long = "span-bed-gaps")]
    #[clap(help_heading = Some("Phase parameters"))]
    pub span_bed_gaps: bool,

    /// Number of threads to use
    #[clap(long = "threads")]
    #[clap(value_name = "THREADS")]
    #[clap(default_value = "1")]
    pub threads: usize,

    /// Enable verbose output.
    #[clap(short = 'v')]
    #[clap(long = "verbose")]
    #[clap(action = clap::ArgAction::Count)]
    pub verbosity: u8,
}

pub fn check_phase_compare_settings(mut settings: PhaseCompareSettings) -> anyhow::Result<PhaseCompareSettings> {
    settings.aardvark_version = FULL_VERSION.clone();
    info!("Aardvark version: {:?}", settings.aardvark_version);
    info!("Sub-command: phase-compare");

    info!("Inputs:");
    check_required_filename(&settings.truth_vcf_filename, "Truth VCF")?;
    info!("\tTruth VCF: {:?}", settings.truth_vcf_filename);
    if settings.truth_sample.is_empty() {
        settings.truth_sample = get_vcf_sample_name(&settings.truth_vcf_filename, 0)?;
    }
    info!("\tTruth sample: {:?}", settings.truth_sample);

    check_required_filename(&settings.query_vcf_filename, "Query VCF")?;
    info!("\tQuery VCF: {:?}", settings.query_vcf_filename);
    if settings.query_sample.is_empty() {
        settings.query_sample = get_vcf_sample_name(&settings.query_vcf_filename, 0)?;
    }
    info!("\tQuery sample: {:?}", settings.query_sample);

    check_required_filename(&settings.regions, "Regions")?;
    info!("\tRegions: {:?}", settings.regions);

    info!("Outputs:");
    info!("\tCompare label: {:?}", settings.compare_label);
    info!("\tOutput folder: {:?}", settings.output_folder);
    if let Some(debug_folder) = settings.debug_folder.as_ref() {
        info!("\tDebug folder: {debug_folder:?}");
    }

    info!("Variant parsing:");
    info!("\tVariant trimming: {}", if settings.disable_variant_trimming { "DISABLED" } else { "ENABLED" });

    info!("Phase parameters:");
    info!("\tMax window length: {}", settings.max_window_length);
    info!("\tSpan BED gaps: {}", if settings.span_bed_gaps { "ENABLED" } else { "DISABLED" });

    if settings.threads == 0 {
        settings.threads = 1;
    }
    info!("Processing threads: {}", settings.threads);

    Ok(settings)
}
