
use anyhow::ensure;

use crate::data_types::coordinates::Coordinates;
use crate::data_types::loaded_variant::LoadedVariant;

/// Data structure with a generic number of input VCF files that variants can get pulled from
#[derive(Debug)]
pub struct MultiRegion {
    /// Unique identifier for the comparison region
    region_id: u64,
    /// The full region we are comparing
    coordinates: Coordinates,
    /// Loaded variants, one list per input
    variants: Vec<Vec<LoadedVariant>>,
}

impl MultiRegion {
    /// General constructor with checks
    /// # Arguments
    /// * `region_id` - unique ID for the region
    /// * `coordinates` - coordinates for the full region getting compared
    /// * `variants` - loaded variants in each set
    /// # Errors
    /// * if any variants are multi-allelic
    pub fn new(
        region_id: u64, coordinates: Coordinates,
        variants: Vec<Vec<LoadedVariant>>
    ) -> anyhow::Result<Self> {
        // verify no multi-ALT inputs
        for (i, input) in variants.iter().enumerate() {
            ensure!(
                input.iter().all(|loaded| loaded.variant().convert_index(0) == 0),
                "Unsupported multi-alt variant detected in input {i}"
            );
        }

        Ok(Self {
            region_id, coordinates,
            variants
        })
    }

    /// Consumes the region and returns its owned fields.
    /// # Returns
    /// The region id, coordinates, and per-sample loaded variants.
    pub fn into_parts(self) -> (u64, Coordinates, Vec<Vec<LoadedVariant>>) {
        (self.region_id, self.coordinates, self.variants)
    }

    // various getters
    pub fn region_id(&self) -> u64 {
        self.region_id
    }

    pub fn coordinates(&self) -> &Coordinates {
        &self.coordinates
    }

    pub fn variants(&self) -> &[Vec<LoadedVariant>] {
        &self.variants
    }

    pub fn variants_mut(&mut self) -> &mut [Vec<LoadedVariant>] {
        &mut self.variants
    }
}
