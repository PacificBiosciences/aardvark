/*!
# Data types module
Contains various data types that are used throughout the library.
These are intended to be self-contained units that can be used by multiple modules within the library.
*/
/// One query phase block, from its first phased heterozygous entry to its last
pub mod block_span;
/// Block statistics for one chromosome
pub mod block_stats;
/// Contains comparison benchmark results for a given sub-unit of the full task
pub mod compare_benchmark;
/// Contains comparison regions which serve as a sub-unit for solving
pub mod compare_region;
/// Wrapper for coordinates with some additional functionalities
pub mod coordinates;
/// Wrapper containing SummaryMetrics for GT, HAP, BASEPAIR, and the variant-level metrics
pub mod grouped_metrics;
/// Wrapper that bundles a variant with its zygosity and phase set
pub mod loaded_variant;
/// Contains merging benchmark results for VCF merging
pub mod merge_benchmark;
/// Contains comparison regions for multiple inputs, which serve as a sub-unit for solving
pub mod multi_region;
/// Different phasing-based enumerations
pub mod phase_enums;
/// Contains tracker for TP, FP, FN and derived metrics
pub mod summary_metrics;
/// Switch events indexed by chromosome so the ones inside a block can be looked up
pub mod switch_index;
/// Contains variant-specific metrics that will end up in a VCF debug file
pub mod variant_metrics;
/// Contains variant definition functionality and checks
pub mod variants;
