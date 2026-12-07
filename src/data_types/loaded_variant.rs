
use crate::data_types::phase_enums::PhasedZygosity;
use crate::data_types::variants::Variant;

/// One variant from the shared loader.
/// This is primarily a wrapper that bundles a variant, its zygosity, and its phase set.
#[derive(Clone, Debug, PartialEq)]
pub struct LoadedVariant {
    /// The variant alleles and position
    variant: Variant,
    /// Genotype zygosity for this variant
    zygosity: PhasedZygosity,
    /// Phase-set id from the `PS` tag.
    /// `None` means the tag was missing, the value was missing, or it was `"."`.
    phase_set: Option<u64>,
}

impl LoadedVariant {
    /// Bundles a variant with the zygosity and phase set read for it.
    /// # Arguments
    /// * `variant` - the parsed variant
    /// * `zygosity` - the genotype zygosity
    /// * `phase_set` - the `PS` value, or `None` when the record had no phase set
    pub fn new(variant: Variant, zygosity: PhasedZygosity, phase_set: Option<u64>) -> Self {
        Self { variant, zygosity, phase_set }
    }

    // getters
    pub fn variant(&self) -> &Variant {
        &self.variant
    }

    pub fn zygosity(&self) -> PhasedZygosity {
        self.zygosity
    }

    pub fn phase_set(&self) -> Option<u64> {
        self.phase_set
    }
}
