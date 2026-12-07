
use anyhow::ensure;

use crate::data_types::coordinates::Coordinates;
use crate::data_types::loaded_variant::LoadedVariant;
use crate::data_types::multi_region::MultiRegion;

/// Structure containing all the necessary information to solve a problem.
/// In theory, almost no file I/O should be necessary after loading a problem.
/// Intended to be a self-contained unit-of-work that can be parallelized out.
#[derive(Debug)]
pub struct CompareRegion {
    /// Unique identifier for the comparison region
    region_id: u64,
    /// The full region we are comparing
    coordinates: Coordinates,
    /// Truth variants
    truth_variants: Vec<LoadedVariant>,
    /// Query variants
    query_variants: Vec<LoadedVariant>,
}

impl CompareRegion {
    /// General constructor with checks
    /// # Arguments
    /// * `region_id` - unique ID for the region
    /// * `coordinates` - coordinates for the full region getting compared
    /// * `truth_variants` - variants in the truth set
    /// * `query_variants` - variants in the query set
    /// # Errors
    /// * if any variants are multi-allelic
    pub fn new(
        region_id: u64, coordinates: Coordinates,
        truth_variants: Vec<LoadedVariant>,
        query_variants: Vec<LoadedVariant>
    ) -> anyhow::Result<Self> {
        // verify there are no multi-ALT sites provided; i.e., they have been pre-split for us
        ensure!(
            truth_variants.iter().all(|loaded| loaded.variant().convert_index(0) == 0),
            "Unsupported multi-alt variant detected in truth_variants"
        );
        ensure!(
            query_variants.iter().all(|loaded| loaded.variant().convert_index(0) == 0),
            "Unsupported multi-alt variant detected in query_variants"
        );
        Ok(Self {
            region_id, coordinates,
            truth_variants,
            query_variants
        })
    }

    /// This will return the coordinates containing all of the truth and query variants.
    /// It should always be a subset of `coordinates` if the inputs are valid.
    pub fn var_coordinates(&self) -> Coordinates {
        let chrom = self.coordinates.chrom().to_string();
        let min_truth = self.truth_variants.first().map(|v| v.variant().position()).unwrap_or(u64::MAX);
        let min_query = self.query_variants.first().map(|v| v.variant().position()).unwrap_or(u64::MAX);
        let start = min_truth.min(min_query);

        let max_truth = self.truth_variants.last().map(|v| v.variant().position() + v.variant().ref_len() as u64).unwrap_or(u64::MIN);
        let max_query = self.query_variants.last().map(|v| v.variant().position() + v.variant().ref_len() as u64).unwrap_or(u64::MIN);
        let end = max_truth.max(max_query);

        Coordinates::new(chrom, start, end)
    }

    /// Total length of the truth and query alleles in this region.
    /// A homozygous alternate contributes its length twice.
    pub fn combined_variant_length(&self) -> usize {
        allele_length(&self.truth_variants)
            + allele_length(&self.query_variants)
    }

    // various getters
    pub fn region_id(&self) -> u64 {
        self.region_id
    }

    pub fn coordinates(&self) -> &Coordinates {
        &self.coordinates
    }

    pub fn truth_variants(&self) -> &[LoadedVariant] {
        &self.truth_variants
    }

    pub fn query_variants(&self) -> &[LoadedVariant] {
        &self.query_variants
    }
}

/// Sum of allele lengths, counting each copy of a homozygous alternate.
/// # Arguments
/// * `variants` - loaded variants
fn allele_length(variants: &[LoadedVariant]) -> usize {
    variants.iter()
        .map(|loaded| loaded.variant().raw_allele_space() * usize::from(loaded.zygosity().to_allele_count()))
        .sum()
}

impl TryFrom<MultiRegion> for CompareRegion {
    type Error = anyhow::Error;

    fn try_from(value: MultiRegion) -> Result<Self, Self::Error> {
        ensure!(value.variants().len() == 2, "Cannot convert MultiRegion with variants != 2");

        // move the region fields out instead of cloning them
        let (region_id, coordinates, variants) = value.into_parts();
        let mut v = variants.into_iter();
        let truth_variants = v.next().unwrap();
        let query_variants = v.next().unwrap();
        Self::new(region_id, coordinates, truth_variants, query_variants)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data_types::phase_enums::PhasedZygosity;
    use crate::data_types::variants::Variant;

    /// A region can be built from loaded variants on each side.
    #[test]
    fn test_compare_region() {
        // basic single variant SNV region
        let _good_region = CompareRegion::new(0,
            Coordinates::new("chr1".to_string(), 0, 20),
            vec![LoadedVariant::new(
                Variant::new_snv(0, 10, b"A".to_vec(), b"C".to_vec()).unwrap(),
                PhasedZygosity::UnphasedHeterozygous,
                None
            )],
            vec![]
        ).unwrap();
    }

    /// A homozygous alternate contributes twice the length of a heterozygous allele.
    #[test]
    fn test_combined_variant_length() {
        let deletion = Variant::new_deletion(0, 10, b"ACGT".to_vec(), b"A".to_vec()).unwrap();
        let region = CompareRegion::new(0,
            Coordinates::new("chr1".to_string(), 0, 20),
            vec![LoadedVariant::new(deletion.clone(), PhasedZygosity::HomozygousAlternate, None)],
            vec![LoadedVariant::new(deletion, PhasedZygosity::UnphasedHeterozygous, None)]
        ).unwrap();
        // homozygous 4 bp plus heterozygous 4 bp
        assert_eq!(region.combined_variant_length(), 12);
    }
}