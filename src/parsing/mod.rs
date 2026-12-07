/*!
# Parsing module
Contains the logic for parsing input files into meaningful structs / data.
*/
/// Helper functions for noodles
pub mod noodles_helper;
/// Block statistics loaded from a VCF, with the header contig lengths
pub mod vcf_block_stats;
/// Handles creation of blocks that serve as sub-problems by parsing VCF files
pub mod region_generation;
/// Parser for the stratifications that enables lookups afterwards
pub mod stratifications;
