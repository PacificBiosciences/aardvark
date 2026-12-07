
use anyhow::Context;
use indexmap::IndexMap;
use indicatif::{ParallelProgressIterator, ProgressBar, ProgressIterator};
use log::{LevelFilter, debug, error, info, warn};
use rayon::prelude::*;
use rust_lib_reference_genome::reference_genome::ReferenceGenome;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use aardvark_bio::cli::compare::{CompareSettings, check_compare_settings};
use aardvark_bio::cli::core::{Commands, get_cli};
use aardvark_bio::cli::merge::{MergeSettings, check_merge_settings};
use aardvark_bio::cli::phase_compare::{PhaseCompareSettings, check_phase_compare_settings};
use aardvark_bio::data_types::compare_benchmark::CompareBenchmark;
use aardvark_bio::data_types::compare_region::CompareRegion;
use aardvark_bio::data_types::grouped_metrics::MetricsType;
use aardvark_bio::data_types::merge_benchmark::MergeBenchmark;
use aardvark_bio::data_types::multi_region::MultiRegion;
use aardvark_bio::merge_solver::{MergeConfigBuilder, solve_merge_region};
use aardvark_bio::parsing::vcf_block_stats::VcfBlockStats;
use aardvark_bio::parsing::region_generation::RegionIterator;
use aardvark_bio::parsing::stratifications::Stratifications;
use aardvark_bio::phase_solver::{PhaseScore, collapse_regions_by_chromosome, score_phase_region};
use aardvark_bio::util::json_io::save_json;
use aardvark_bio::util::progress_bar::{get_basepair_progress_style, get_progress_style};
use aardvark_bio::waffle_solver::{solve_compare_region, CompareConfigBuilder};
use aardvark_bio::writers::compare_parallel::write_compare_outputs;
use aardvark_bio::writers::merge_summary::MergeSummaryWriter;
use aardvark_bio::writers::phase_stats::PhaseStatsWriter;
use aardvark_bio::writers::phase_summary::PhaseSummaryWriter;
use aardvark_bio::writers::phase_switches::write_switches;
use aardvark_bio::writers::region_sequence::RegionSequenceWriter;
use aardvark_bio::writers::region_summary::RegionSummaryWriter;
use aardvark_bio::writers::summary::SummaryWriter;
use aardvark_bio::writers::variant_categorizer::VariantCategorizer;
use aardvark_bio::writers::variant_merger::{VariantMerger, index_merger};

fn run_compare(settings: CompareSettings) {
    // start the timer
    let start_time = Instant::now();

    // set up logging before we check the other settings
    let filter_level: LevelFilter = match settings.verbosity {
        0 => LevelFilter::Info,
        1 => LevelFilter::Debug,
        _ => LevelFilter::Trace
    };
    env_logger::builder()
        .format_timestamp_millis()
        .filter_level(filter_level)
        .init();

    let settings = match check_compare_settings(settings) {
        Ok(s) => s,
        Err(e) => {
            error!("Error while verifying settings: {e:#}");
            std::process::exit(exitcode::CONFIG);
        }
    };

    // set up the number of threads for rayon
    match rayon::ThreadPoolBuilder::new().num_threads(settings.threads as usize).build_global() {
        Ok(()) => {},
        Err(e) => {
            error!("Error while building thread pool: {e}");
            std::process::exit(exitcode::OSERR);
        }
    };

    // create the primary output folder
    info!("Creating output folder at {:?}...", settings.output_folder);
    match std::fs::create_dir_all(&settings.output_folder) {
        Ok(()) => {},
        Err(e) => {
            error!("Error while creating output folder: {e}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // create a debug folder if specified, files might get created in sub-routines
    if let Some(debug_folder) = settings.debug_folder.as_ref() {
        info!("Creating debug folder at {debug_folder:?}...");
        match std::fs::create_dir_all(debug_folder) {
            Ok(()) => {},
            Err(e) => {
                error!("Error while creating debug folder: {e}");
                std::process::exit(exitcode::IOERR);
            }
        }

        // save the CLI options
        let cli_json = debug_folder.join("cli_settings.json");
        info!("Saving CLI options to {cli_json:?}...");
        if let Err(e) = save_json(&settings, &cli_json) {
            error!("Error while saving CLI options: {e}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // load the reference genome and any stratifications together
    info!("Pre-loading reference genome into memory...");
    if settings.stratifications.is_some() {
        info!("Pre-loading stratifications into memory in parallel...");
    }
    let (reference_result, stratifications_result) = std::thread::scope(|scope| {
        let reference_handle = scope.spawn(|| {
            ReferenceGenome::from_fasta(&settings.reference_fn)
                .map_err(|error| anyhow::Error::msg(format!("{error:?}")))
        });

        let stratifications_result = settings.stratifications.as_deref().map(Stratifications::from_tsv_batch);
        let reference_result = reference_handle.join()
            .map_err(|payload| {
                let message = payload.downcast_ref::<String>().cloned()
                    .or_else(|| payload.downcast_ref::<&str>().map(|message| (*message).to_string()))
                    .unwrap_or_else(|| "reference genome load panicked".to_string());
                anyhow::Error::msg(message)
            })
            .and_then(|result| result);
        (reference_result, stratifications_result)
    });

    // check the results for each
    let reference_genome = match reference_result {
        Ok(rg) => rg,
        Err(e) => {
            error!("Error while loading reference genome: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };
    let stratifications = match stratifications_result {
        Some(Ok(s)) => Some(s),
        Some(Err(e)) => {
            error!("Error while loading stratifications: {e:#}");
            std::process::exit(exitcode::IOERR);
        },
        None => None,
    };

    // check if we're in debug mode
    let skip_count = settings.skip_blocks;
    let take_count = settings.take_blocks;
    let debug_run: bool = if skip_count != 0 || take_count != usize::MAX {
        warn!("Debug run detected, disabling file finalizing steps.");
        warn!("Blocks to skip: {skip_count}");
        warn!("Blocks to process: {take_count}");
        true
    } else {
        false
    };

    if debug_run {
        warn!("Skip is enabled, output make be truncated.");
    }

    // build the metrics to write
    let mut metrics_to_write = vec![
        MetricsType::Genotype,
        MetricsType::Basepair,
    ];
    if settings.enable_haplotype_scoring {
        metrics_to_write.push(MetricsType::Haplotype);
    }
    if settings.enable_weighted_haplotype_scoring {
        metrics_to_write.push(MetricsType::WeightedHaplotype);
    }
    if settings.enable_record_basepair_scoring {
        metrics_to_write.push(MetricsType::RecordBasepair);
    }
    if settings.enable_hpc_basepair_scoring {
        metrics_to_write.push(MetricsType::HpcBasepair);
    }

    // prep any writer accumulators
    // build the summary writer
    let mut summary_writer = SummaryWriter::new(
        settings.compare_label.clone(), metrics_to_write.clone(), stratifications.as_ref()
    );

    let w_threads = settings.threads / 4;
    info!("Opening output VCF files...");
    let (truth_vcf_writer, query_vcf_writer) = match VariantCategorizer::new_writer_pair(
        &settings.truth_vcf_filename, settings.truth_sample.clone(),
        &settings.query_vcf_filename, settings.query_sample.clone(),
        &settings.output_folder, w_threads) {
        Ok(vw) => vw,
        Err(e) => {
            error!("Error while building debug VCF writers: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };

    let region_writer = settings.debug_folder.as_ref().map(|debug_path| {
        info!("Opening debug region writer file...");
        let out_fn = debug_path.join("region_summary.tsv.gz");
        match RegionSummaryWriter::new(&out_fn, metrics_to_write, w_threads) {
            Ok(rsw) => rsw,
            Err(e) => {
                error!("Error while building region summary writer: {e:#}");
                std::process::exit(exitcode::IOERR);
            }
        }
    });

    let region_seq_writer = settings.debug_folder.as_ref().map(|debug_path| {
        info!("Opening debug sequence writer file...");
        let out_fn = debug_path.join("region_sequences.tsv.gz");
        match RegionSequenceWriter::new(&out_fn, settings.threads) {
            Ok(rsw) => rsw,
            Err(e) => {
                error!("Error while building region summary writer: {e:#}");
                std::process::exit(exitcode::IOERR);
            }
        }
    });

    // build the region iterator
    info!("Generating regions to compare...");
    let mut region_iter = match RegionIterator::new_compare_iterator(
        &settings.truth_vcf_filename,
        &settings.truth_sample,
        &settings.query_vcf_filename,
        &settings.query_sample,
        &settings.regions,
        &reference_genome,
        settings.min_variant_gap,
        !settings.disable_variant_trimming,
        settings.soft_max_variant_length.zip(settings.hard_max_variant_length)
    ) {
        Ok(ri) => ri,
        Err(e) => {
            error!("Error while building region iterator: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };

    if settings.threads > 1 && !debug_run {
        // we have parallelization and this is not a debug run, let's pre-load our variant for max efficiency
        info!("Pre-loading all variants...");
        if let Err(e) = region_iter.preload_all_variants() {
            error!("Error while loading all variants into memory: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // first pre-load all the regions we are comparing; this is currently single-threaded
    let mut all_regions: Vec<CompareRegion> = match region_iter
        .skip(skip_count)
        .take(take_count)
        .map(|r| {
            match r {
                Ok(mr) => mr.try_into(), // convert the MultiRegion into a CompareRegion; this shouldn't ever fail given our CLI setup
                Err(e) => Err(e)
            }
        })
        .collect() {
            Ok(region_vec) => region_vec,
            Err(e) => {
                error!("Error while building regions: {e:#}");
                std::process::exit(exitcode::IOERR);
            }
        };
    info!("Region generation complete.");

    // build our configuration
    let compare_config = match CompareConfigBuilder::default()
        .enable_sequences(region_seq_writer.is_some())
        .max_branch_factor(settings.max_branch_factor)
        .enable_hpc_basepair_scoring(settings.enable_hpc_basepair_scoring)
        .build() {
        Ok(cc) => cc,
        Err(e) => {
            error!("Error while building compare config: {e:?}");
            std::process::exit(exitcode::SOFTWARE);
        }
    };

    // largest basepair content first, so a slow region starts while cheap ones are still queued
    all_regions.sort_by_key(|region| std::cmp::Reverse(region.combined_variant_length()));

    // progress is weighted by region size, so the bar does not stall while the largest regions run first
    let num_regions = all_regions.len();
    let total_weight: u64 = all_regions.iter().map(|region| region.combined_variant_length().max(1) as u64).sum();
    let progress_bar = ProgressBar::new(total_weight).with_style(get_basepair_progress_style());
    let completed_regions = AtomicUsize::new(0);

    // run the parallel iterator to solve them
    // par_bridge hands each free thread the next region in sorted order, instead of one thread owning a contiguous block of the largest regions
    info!("Comparing regions...");
    let mut all_results: Vec<(CompareRegion, Option<CompareBenchmark>)> = all_regions.into_iter()
        .par_bridge()
        //.progress_count(num_regions as u64)
        .map(|region| {
            debug!("region = {region:?}");
            let comparison = match solve_compare_region(
                &region, &reference_genome, compare_config, stratifications.as_ref()
            ) {
                Ok(r) => Some(r),
                Err(e) => {
                    error!("Error while solving compare region #{} ({}): {e:#}", region.region_id(), region.coordinates());
                    None
                }
            };
            debug!("Result = {comparison:?}");

            // advance the bar by this region's size, even if it failed
            let done = completed_regions.fetch_add(1, Ordering::Relaxed) + 1;
            progress_bar.inc(region.combined_variant_length().max(1) as u64);
            progress_bar.set_message(format!("({done}/{num_regions} regions)"));
            (region, comparison)
        })
        .collect();

    // finish the progress bar manually since we are tracking it ourselves
    progress_bar.finish();

    // sort them by region ID
    all_results.sort_by_key(|(r, _c)| r.region_id());
    info!("Region comparisons complete, saving all outputs...");

    if let Err(e) = write_compare_outputs(
        all_results, &mut summary_writer, truth_vcf_writer, query_vcf_writer, region_writer, region_seq_writer
    ) {
        error!("Error while saving output files: {e:#}");
        std::process::exit(exitcode::IOERR);
    };

    let joint_metrics = summary_writer.all_metrics().joint_metrics();
    let joint_gt = joint_metrics.gt();
    let joint_hap = joint_metrics.hap();
    let joint_weighted_hap = joint_metrics.weighted_hap();
    let joint_basepair = joint_metrics.basepair();
    let joint_record_bp = joint_metrics.record_bp();
    let joint_hpc_basepair = joint_metrics.hpc_basepair();
    let solved_blocks = summary_writer.solved_blocks();
    let error_blocks = summary_writer.error_blocks();

    info!("Joint GT: {:?}", joint_gt.summary_metrics);
    info!("\tRecall: {:?}", joint_gt.summary_metrics.recall());
    info!("\tPrecision: {:?}", joint_gt.summary_metrics.precision());
    info!("\tF1: {:?}", joint_gt.summary_metrics.f1());
    info!("Joint Basepair: {joint_basepair:?}");
    info!("\tRecall: {:?}", joint_basepair.recall());
    info!("\tPrecision: {:?}", joint_basepair.precision());
    info!("\tF1: {:?}", joint_basepair.f1());
    if settings.enable_haplotype_scoring {
        info!("Joint Hap: {joint_hap:?}");
        info!("\tRecall: {:?}", joint_hap.recall());
        info!("\tPrecision: {:?}", joint_hap.precision());
        info!("\tF1: {:?}", joint_hap.f1());
    }
    if settings.enable_weighted_haplotype_scoring {
        info!("Joint Weighted Hap: {joint_weighted_hap:?}");
        info!("\tRecall: {:?}", joint_weighted_hap.recall());
        info!("\tPrecision: {:?}", joint_weighted_hap.precision());
        info!("\tF1: {:?}", joint_weighted_hap.f1());
    }
    if settings.enable_record_basepair_scoring {
        info!("Joint Record BP: {joint_record_bp:?}");
        info!("\tRecall: {:?}", joint_record_bp.recall());
        info!("\tPrecision: {:?}", joint_record_bp.precision());
        info!("\tF1: {:?}", joint_record_bp.f1());
    }
    if settings.enable_hpc_basepair_scoring {
        info!("Joint HPC Basepair: {joint_hpc_basepair:?}");
        info!("\tRecall: {:?}", joint_hpc_basepair.recall());
        info!("\tPrecision: {:?}", joint_hpc_basepair.precision());
        info!("\tF1: {:?}", joint_hpc_basepair.f1());
    }
    info!("Solved:error blocks: {solved_blocks} : {error_blocks}");

    // now write things
    let summary_fn = settings.output_folder.join("summary.tsv");
    info!("Saving output summary to {summary_fn:?}...");
    if let Err(e) = summary_writer.write_summary(&summary_fn) {
        error!("Error while saving summary file: {e:#}");
        std::process::exit(exitcode::IOERR);
    }

    info!("Comparisons completed in {} seconds.", start_time.elapsed().as_secs_f64());
}

fn run_merge(settings: MergeSettings) {
    // start the timer
    let start_time = Instant::now();

    // set up logging before we check the other settings
    let filter_level: LevelFilter = match settings.verbosity {
        0 => LevelFilter::Info,
        1 => LevelFilter::Debug,
        _ => LevelFilter::Trace
    };
    env_logger::builder()
        .format_timestamp_millis()
        .filter_level(filter_level)
        .init();

    let settings = match check_merge_settings(settings) {
        Ok(s) => s,
        Err(e) => {
            error!("Error while verifying settings: {e:#}");
            std::process::exit(exitcode::CONFIG);
        }
    };

    // set up the number of threads for rayon
    match rayon::ThreadPoolBuilder::new().num_threads(settings.threads as usize).build_global() {
        Ok(()) => {},
        Err(e) => {
            error!("Error while building thread pool: {e}");
            std::process::exit(exitcode::OSERR);
        }
    };

    // create a debug folder if specified, files might get created in sub-routines
    if let Some(debug_folder) = settings.debug_folder.as_ref() {
        info!("Creating debug folder at {debug_folder:?}...");
        match std::fs::create_dir_all(debug_folder) {
            Ok(()) => {},
            Err(e) => {
                error!("Error while creating debug folder: {e}");
                std::process::exit(exitcode::IOERR);
            }
        }

        // save the CLI options
        let cli_json = debug_folder.join("cli_settings.json");
        info!("Saving CLI options to {cli_json:?}...");
        if let Err(e) = save_json(&settings, &cli_json) {
            error!("Error while saving CLI options: {e}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // load the reference genome
    info!("Pre-loading reference genome into memory...");
    let reference_genome = match ReferenceGenome::from_fasta(&settings.reference_fn) {
        Ok(rg) => rg,
        Err(e) => {
            error!("Error while loading reference genome: {e:?}");
            std::process::exit(exitcode::IOERR);
        }
    };

    // build the region iterator
    info!("Generating regions to merge...");
    let mut region_iter = match RegionIterator::new_merge_iterator(
        &settings.vcf_filenames,
        &settings.vcf_samples,
        &settings.merge_regions,
        &reference_genome,
        settings.min_variant_gap,
        !settings.disable_variant_trimming
    ) {
        Ok(ri) => ri,
        Err(e) => {
            error!("Error while building region iterator: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };

    // check if we're in debug mode
    let skip_count = settings.skip_blocks;
    let take_count = settings.take_blocks;
    let debug_run: bool = if skip_count != 0 || take_count != usize::MAX {
        warn!("Debug run detected, disabling file finalizing steps.");
        warn!("Blocks to skip: {skip_count}");
        warn!("Blocks to process: {take_count}");
        true
    } else {
        false
    };

    if debug_run {
        warn!("Skip is enabled, output make be truncated.");
    }

    if settings.threads > 1 && !debug_run {
        // we have parallelization and this is not a debug run, let's pre-load our variant for max efficiency
        info!("Pre-loading all variants...");
        if let Err(e) = region_iter.preload_all_variants() {
            error!("Error while loading all variants into memory: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // first pre-load all the regions we are comparing; this is currently single-threaded
    let all_regions: Vec<MultiRegion> = match region_iter
        .skip(skip_count)
        .take(take_count)
        .collect() {
            Ok(region_vec) => region_vec,
            Err(e) => {
                error!("Error while building regions: {e:#}");
                std::process::exit(exitcode::IOERR);
            }
        };
    info!("Region generation complete.");

    // build our merge configuration
    let merge_config = match MergeConfigBuilder::default()
        .no_conflict_enabled(settings.enable_no_conflict)
        .majority_voting_enabled(settings.enable_voting)
        .conflict_selection(settings.conflict_selection)
        .max_branch_factor(settings.max_branch_factor)
        .build() {
        Ok(mc) => mc,
        Err(e) => {
            error!("Error while building merge config: {e:?}");
            std::process::exit(exitcode::SOFTWARE);
        }
    };

    // run the parallel iterator to solve them
    let style = get_progress_style();
    info!("Merging regions...");
    let mut all_results: Vec<(MultiRegion, Option<MergeBenchmark>)> = all_regions.into_par_iter()
        //.progress_count(num_regions as u64)
        .map(|region| {
            debug!("region = {region:?}");
            let comparison = match solve_merge_region(&region, &reference_genome, merge_config) {
                Ok(r) => Some(r),
                Err(e) => {
                    error!("Error while solving merge region #{} ({}): {e:#}", region.region_id(), region.coordinates());
                    None
                }
            };
            debug!("Result = {comparison:?}");
            (region, comparison)
        })
        .progress_with_style(style)
        .collect();

    // sort them by region ID
    all_results.sort_by_key(|(r, _c)| r.region_id());
    info!("Region merging complete, saving all outputs...");

    // now save all our result outputs
    let w_threads = settings.threads / 3;
    let mut merged_writer = match VariantMerger::new(
        &settings.vcf_filenames, settings.vcf_tags.clone(),
        &settings.output_vcf_folder, settings.vcf_samples[0].clone(),
        w_threads
    ) {
        Ok(mw) => mw,
        Err(e) => {
            error!("Error while creating variant writer: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };

    let mut summary_writer = if settings.output_summary_filename.is_some() {
        Some(MergeSummaryWriter::default())
    } else {
        None
    };

    // iterate over each output and save the relevant info
    let mut solved_blocks = 0;
    let mut error_blocks = 0;
    let style = get_progress_style();
    for (region, opt_benchmark) in all_results.into_iter().progress_with_style(style) {
        if let Some(benchmark) = opt_benchmark {
            // writer updates
            if let Err(e) = merged_writer.write_results(&region, &benchmark) {
                error!("Error while writing merged VCF results: {e:#}");
                std::process::exit(exitcode::IOERR);
            }

            // stat update if we're tracking that
            if let Some(writer) = summary_writer.as_mut() {
                writer.add_merge_benchmark(&region, &benchmark);
            }

            // stats this loop tracks
            solved_blocks += 1;
        } else {
            error_blocks += 1;
        }
    }
    info!("Solved:error blocks: {solved_blocks} : {error_blocks}");

    // now write things
    if let Some(summary_fn) = settings.output_summary_filename.as_deref() {
        info!("Saving output summary to {summary_fn:?}...");
        if let Err(e) = summary_writer.unwrap().write_summary(summary_fn, &settings.vcf_tags) {
            error!("Error while saving summary file: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // index the VCFs
    info!("Indexing all merged VCF files...");
    if let Err(e) = index_merger(&settings.output_vcf_folder, merged_writer) {
        error!("Error while indexing merged VCF files: {e:#}");
        std::process::exit(exitcode::IOERR);
    }

    info!("Merge completed in {} seconds.", start_time.elapsed().as_secs_f64());
}

fn run_phase_compare(settings: PhaseCompareSettings) {
    // start the timer
    let start_time = Instant::now();

    // set up logging before we check the other settings
    let filter_level: LevelFilter = match settings.verbosity {
        0 => LevelFilter::Info,
        1 => LevelFilter::Debug,
        _ => LevelFilter::Trace
    };
    env_logger::builder()
        .format_timestamp_millis()
        .filter_level(filter_level)
        .init();

    let settings = match check_phase_compare_settings(settings) {
        Ok(s) => s,
        Err(e) => {
            error!("Error while verifying settings: {e:#}");
            std::process::exit(exitcode::CONFIG);
        }
    };

    // set up the number of threads for rayon
    match rayon::ThreadPoolBuilder::new().num_threads(settings.threads).build_global() {
        Ok(()) => {},
        Err(e) => {
            error!("Error while building thread pool: {e}");
            std::process::exit(exitcode::OSERR);
        }
    };

    info!("Creating output folder at {:?}...", settings.output_folder);
    match std::fs::create_dir_all(&settings.output_folder) {
        Ok(()) => {},
        Err(e) => {
            error!("Error while creating output folder: {e}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // create a debug folder if specified, files might get created in sub-routines
    if let Some(debug_folder) = settings.debug_folder.as_ref() {
        info!("Creating debug folder at {debug_folder:?}...");
        match std::fs::create_dir_all(debug_folder) {
            Ok(()) => {},
            Err(e) => {
                error!("Error while creating debug folder: {e}");
                std::process::exit(exitcode::IOERR);
            }
        }

        let cli_json = debug_folder.join("cli_settings.json");
        info!("Saving CLI options to {cli_json:?}...");
        if let Err(e) = save_json(&settings, &cli_json) {
            error!("Error while saving CLI options: {e}");
            std::process::exit(exitcode::IOERR);
        }
    }

    info!("Loading query phase blocks...");
    let vcf_block_stats = match VcfBlockStats::load_vcf(
        &settings.query_vcf_filename,
        &settings.query_sample,
        !settings.disable_variant_trimming,
    ) {
        Ok(load) => load,
        Err(e) => {
            error!("Error while loading query phase blocks: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };

    info!("Generating regions to compare...");
    let mut region_iter = match RegionIterator::new_phase_compare_iterator(
        &settings.truth_vcf_filename,
        &settings.truth_sample,
        &settings.query_vcf_filename,
        &settings.query_sample,
        &settings.regions,
        !settings.disable_variant_trimming,
    ) {
        Ok(ri) => ri,
        Err(e) => {
            error!("Error while building region iterator: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };

    if settings.threads > 1 {
        // we have parallelization, let's pre-load our variant for max efficiency
        info!("Pre-loading all variants...");
        if let Err(e) = region_iter.preload_all_variants() {
            error!("Error while loading all variants into memory: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    }

    // first collect all the regions, one per BED interval; this is currently single-threaded
    let all_regions: Vec<MultiRegion> = match region_iter.by_ref().collect() {
        Ok(region_vec) => region_vec,
        Err(e) => {
            error!("Error while building regions: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    };
    info!("Region generation complete.");

    // each region is scored on its own, but with --span-bed-gaps the regions of a chromosome are one region so pairs can cross the gaps
    let scored_regions = if settings.span_bed_gaps {
        match collapse_regions_by_chromosome(all_regions) {
            Ok(regions) => regions,
            Err(e) => {
                error!("Error while combining regions: {e:#}");
                std::process::exit(exitcode::SOFTWARE);
            }
        }
    } else {
        all_regions
    };

    // run each region in parallel
    info!("Scoring phase relationships...");
    let max_window_length = settings.max_window_length;
    let results: Result<Vec<(String, PhaseScore)>, anyhow::Error> = scored_regions.into_par_iter()
        .progress_with_style(get_progress_style())
        .map(|mut region| {
            let chromosome = region.coordinates().chrom().to_string();
            let score = score_phase_region(&mut region, max_window_length)
                .with_context(|| format!("Error while scoring {}", region.coordinates()))?;
            Ok((chromosome, score))
        })
        .collect();

    // collect the results and handle any errors
    let results = match results {
        Ok(results) => results,
        Err(e) => {
            error!("Error while scoring regions: {e:#}");
            std::process::exit(exitcode::SOFTWARE);
        }
    };

    // scored units are already in BED order; a chromosome with no scored variants is omitted
    let mut totals: IndexMap<String, PhaseScore> = IndexMap::new();
    for (chromosome, score) in results {
        *totals.entry(chromosome).or_default() += score;
    }

    // write the per-chromosome totals and the ALL row
    let writer = PhaseSummaryWriter::new(settings.compare_label.clone());
    let summary_fn = settings.output_folder.join("phase_summary.tsv");
    info!("Saving phase summary to {summary_fn:?}...");
    if let Err(e) = writer.write(&totals, &summary_fn) {
        error!("Error while saving phase summary: {e:#}");
        std::process::exit(exitcode::IOERR);
    }

    // switch events split the query blocks for NGC50, and the debug table writes the same list
    let events: Vec<_> = totals.values()
        .flat_map(|score| score.switches().events().iter().cloned())
        .collect();

    // save the phase statistics
    let stats_fn = settings.output_folder.join("phase_stats.tsv");
    info!("Saving phase statistics to {stats_fn:?}...");
    let stats_writer = PhaseStatsWriter::new(settings.compare_label.clone());
    if let Err(e) = stats_writer.write(&vcf_block_stats, &events, &stats_fn) {
        error!("Error while saving phase statistics: {e:#}");
        std::process::exit(exitcode::IOERR);
    }

    // variant accounting and each state change are written only when a debug folder was requested
    if let Some(debug_folder) = settings.debug_folder.as_ref() {
        let extended_fn = debug_folder.join("phase_summary_extended.tsv");
        info!("Saving extended phase summary to {extended_fn:?}...");
        if let Err(e) = writer.write_extended(&totals, &extended_fn) {
            error!("Error while saving extended phase summary: {e:#}");
            std::process::exit(exitcode::IOERR);
        }

        let switches_fn = debug_folder.join("switches.tsv");
        info!("Saving switch events to {switches_fn:?}...");
        if let Err(e) = write_switches(&events, &switches_fn) {
            error!("Error while saving switch events: {e:#}");
            std::process::exit(exitcode::IOERR);
        }
    }

    info!("Phase comparison completed in {} seconds.", start_time.elapsed().as_secs_f64());
}

fn main() {
    let cli = get_cli();
    match cli.command {
        Commands::Compare(settings) => {
            run_compare(*settings);
        },
        Commands::Merge(settings) => {
            run_merge(*settings);
        },
        Commands::PhaseCompare(settings) => {
            run_phase_compare(*settings);
        }
    }

    info!("Process finished successfully.");
}
