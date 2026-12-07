/*!
# CLI module
Command line interface functionality that is specific to Aardvark.
*/

/// The main CLI module that contains the top-level CLI parser and help text
pub mod core;
/// The compare CLI subcommand
pub mod compare;
/// The merge CLI subcommand
pub mod merge;
/// The phase-compare CLI subcommand
pub mod phase_compare;
