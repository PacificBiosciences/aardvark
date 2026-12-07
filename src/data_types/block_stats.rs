
use anyhow::Context;
use indexmap::IndexMap;
use std::ops::AddAssign;

use crate::data_types::block_span::BlockSpan;
use crate::data_types::loaded_variant::LoadedVariant;
use crate::data_types::switch_index::SwitchIndex;

/// Heterozygous and homozygous counts.
/// Chromosome totals add these without joining block spans.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GenotypeCounts {
    /// Phased heterozygous entries.
    het_phased: u64,
    /// Heterozygous entries whose genotype is not phased.
    het_unphased: u64,
    /// Homozygous entries.
    hom: u64,
}

impl GenotypeCounts {
    // getters
    pub fn het_phased(&self) -> u64 { self.het_phased }
    pub fn het_unphased(&self) -> u64 { self.het_unphased }
    pub fn hom(&self) -> u64 { self.hom }
}

// implements `+=` from owned counts by forwarding to the borrowed form
impl AddAssign for GenotypeCounts {
    fn add_assign(&mut self, rhs: Self) {
        self.add_assign(&rhs);
    }
}

// implements the `+=` operator so the ALL row can sum genotype counts
impl AddAssign<&Self> for GenotypeCounts {
    fn add_assign(&mut self, rhs: &Self) {
        self.het_phased += rhs.het_phased;
        self.het_unphased += rhs.het_unphased;
        self.hom += rhs.hom;
    }
}

/// Block statistics for one chromosome.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BlockStats {
    /// Heterozygous and homozygous counts.
    counts: GenotypeCounts,
    /// Phase set to the block it forms. `None` is the shared missing-`PS` block.
    blocks: IndexMap<Option<u64>, BlockSpan>,
}

impl BlockStats {
    /// Counts one loaded query entry and extends the block of a phased heterozygous entry.
    /// # Arguments
    /// * `variant` - one entry from the query loader
    pub fn add_variant(&mut self, variant: &LoadedVariant) {
        let zygosity = variant.zygosity();
        if zygosity.is_phased() {
            // phased het - the above checks for both
            self.counts.het_phased += 1;

            // add the position to the corresponding block
            let position = variant.variant().position();
            self.blocks.entry(variant.phase_set())
                .and_modify(|span| span.include(position))
                .or_insert_with(|| BlockSpan::new(position));
        } else if zygosity.is_heterozygous() {
            // heterozygous - not phased
            self.counts.het_unphased += 1;
        } else if zygosity.is_homozygous() {
            // homozygous - not phased
            self.counts.hom += 1;
        }
    }

    /// Returns the number of phase blocks, including singletons.
    pub fn block_count(&self) -> u64 {
        self.blocks.len() as u64
    }

    /// Returns the number of blocks that contain one phased heterozygous entry.
    pub fn singleton_count(&self) -> u64 {
        self.blocks.values().filter(|span| span.count() == 1).count() as u64
    }

    /// Returns each block length, `last - first + 1`.
    pub fn block_lengths(&self) -> Vec<u64> {
        self.blocks.values().map(BlockSpan::length).collect()
    }

    /// Returns the mean block length in bases, rounded to the nearest base.
    /// A chromosome with no blocks has no mean.
    pub fn mean_block_length(&self) -> Option<u64> {
        mean_length(&self.block_lengths())
    }

    /// Splits each block at the switch edges found inside its span and returns the piece lengths.
    /// The span between the two sites of an edge belongs to neither piece.
    /// A flip leaves the enclosed site as a piece of length 1.
    /// A block with no edges inside it stays one piece.
    /// # Arguments
    /// * `chrom` - chromosome these blocks are on
    /// * `switches` - the indexed switch events
    /// # Errors
    /// * if two edges inside one block overlap
    pub fn split_at_switches(&self, chrom: &str, switches: &SwitchIndex) -> anyhow::Result<Vec<u64>> {
        // one block at a time, querying the switches inside its span
        let mut pieces = Vec::new();
        for span in self.blocks.values() {
            let cuts = switches.edges_within(chrom, span.first(), span.last());
            pieces.extend(span.piece_lengths(&cuts).with_context(|| format!("Block on {chrom} from {} to {} has overlapping switch edges", span.first(), span.last()))?);
        }
        Ok(pieces)
    }

    /// Returns the heterozygous and homozygous counts without the block spans.
    pub fn genotype_counts(&self) -> GenotypeCounts {
        self.counts
    }

    // getters
    pub fn het_phased(&self) -> u64 { self.counts.het_phased() }
    pub fn het_unphased(&self) -> u64 { self.counts.het_unphased() }
    pub fn hom(&self) -> u64 { self.counts.hom() }
}

/// Returns the length at which the longest-first sum reaches half of `genome`.
/// The result is 0 when the lengths never reach that half.
/// # Arguments
/// * `lengths` - block or piece lengths, in bases
/// * `genome` - genome size, in bases
pub fn ng50(lengths: &[u64], genome: u64) -> u64 {
    // longest first, then the length that crosses half the genome
    let mut ordered = lengths.to_vec();
    ordered.sort();
    let target = (genome as f64) * 0.5;
    let mut total = 0u64;
    for length in ordered.into_iter().rev() {
        total += length;
        if (total as f64) >= target {
            return length;
        }
    }
    0
}

/// Returns the mean length in bases, rounded to the nearest base.
/// An empty list has no mean.
/// # Arguments
/// * `lengths` - block or piece lengths, in bases
pub fn mean_length(lengths: &[u64]) -> Option<u64> {
    if lengths.is_empty() {
        return None;
    }
    let sum: u64 = lengths.iter().sum();
    let count = lengths.len() as u64;
    Some((sum + count / 2) / count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data_types::phase_enums::PhasedZygosity;
    use crate::data_types::variants::Variant;
    use crate::phase_solver::{SwitchEvent, SwitchType};

    /// Builds a heterozygous SNV with the given zygosity and phase set.
    /// # Arguments
    /// * `position` - 0-based position
    /// * `zygosity` - genotype zygosity
    /// * `phase_set` - phase-set id, or `None` when the record had none
    fn het(position: u64, zygosity: PhasedZygosity, phase_set: Option<u64>) -> LoadedVariant {
        LoadedVariant::new(Variant::new_snv(0, position, b"A".to_vec(), b"C".to_vec()).unwrap(), zygosity, phase_set)
    }

    /// One chromosome counts phased hets, unphased hets, and homozygotes, and each phase set stays its own block.
    #[test]
    fn test_counts_genotypes_and_keeps_phase_sets() {
        let mut stats = BlockStats::default();
        stats.add_variant(&het(10, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(30, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(5, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(12, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(8, PhasedZygosity::PhasedHet01, Some(2)));
        stats.add_variant(&het(4, PhasedZygosity::UnphasedHeterozygous, None));
        stats.add_variant(&het(4, PhasedZygosity::HomozygousAlternate, None));
        stats.add_variant(&het(1, PhasedZygosity::HomozygousReference, None));
        assert_eq!(stats.het_phased(), 5);
        assert_eq!(stats.het_unphased(), 1);
        assert_eq!(stats.hom(), 2);
        assert_eq!(stats.block_count(), 2);
        assert_eq!(stats.singleton_count(), 1);
        assert_eq!(stats.block_lengths(), vec![26, 1]);
    }

    /// A block with one phased heterozygous entry is a singleton, and a second entry in that phase set is not.
    #[test]
    fn test_singleton_is_one_phased_entry() {
        let mut stats = BlockStats::default();
        stats.add_variant(&het(3, PhasedZygosity::PhasedHet10, Some(4)));
        assert_eq!(stats.block_count(), 1);
        assert_eq!(stats.singleton_count(), 1);
        assert_eq!(stats.block_lengths(), vec![1]);

        stats.add_variant(&het(9, PhasedZygosity::PhasedHet10, Some(4)));
        assert_eq!(stats.singleton_count(), 0);
        assert_eq!(stats.block_count(), 1);
        assert_eq!(stats.mean_block_length(), Some(7));
    }

    /// Phased heterozygous entries with no PS value share one block on the chromosome.
    #[test]
    fn test_missing_phase_set_shares_one_block() {
        let mut stats = BlockStats::default();
        stats.add_variant(&het(0, PhasedZygosity::PhasedHet01, None));
        stats.add_variant(&het(8, PhasedZygosity::PhasedHet10, None));
        stats.add_variant(&het(3, PhasedZygosity::PhasedHet01, Some(1)));
        assert_eq!(stats.block_count(), 2);
        assert_eq!(stats.het_phased(), 3);
        assert_eq!(stats.block_lengths(), vec![9, 1]);
    }

    /// The NG50 is the length where the longest-first sum reaches half the genome, and 0 when it never does.
    #[test]
    fn test_ng50_reaches_half_or_zero() {
        assert_eq!(ng50(&[10, 20, 30], 100), 20);
        assert_eq!(ng50(&[1], 100), 0);
        assert_eq!(ng50(&[], 100), 0);
    }

    /// A lone switch drops the span between its sites, and a flip leaves the middle site as a piece of length 1.
    #[test]
    fn test_switch_and_flip_piece_lengths() {
        let mut stats = BlockStats::default();
        stats.add_variant(&het(0, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(10, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(20, PhasedZygosity::PhasedHet01, Some(1)));
        let index = |events: &[SwitchEvent]| SwitchIndex::new(events).unwrap();
        assert_eq!(stats.split_at_switches("chr1", &index(&[])).unwrap(), vec![21]);
        assert_eq!(stats.split_at_switches("chr1", &index(&[SwitchEvent::new("chr1", 0, 11, SwitchType::Switch)])).unwrap(), vec![1, 11]);
        let flip = [SwitchEvent::new("chr1", 0, 11, SwitchType::SwitchFlip), SwitchEvent::new("chr1", 10, 21, SwitchType::SwitchFlip)];
        assert_eq!(stats.split_at_switches("chr1", &index(&flip)).unwrap(), vec![1, 1, 1]);
    }

    /// An edge on another chromosome, or one that reaches outside the block, leaves the block whole.
    #[test]
    fn test_event_outside_block_is_ignored() {
        let mut stats = BlockStats::default();
        stats.add_variant(&het(10, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(30, PhasedZygosity::PhasedHet01, Some(1)));
        let events = [
            SwitchEvent::new("chr2", 10, 31, SwitchType::Switch),
            SwitchEvent::new("chr1", 0, 11, SwitchType::Switch),
            SwitchEvent::new("chr1", 30, 41, SwitchType::Switch),
            SwitchEvent::new("chr1", 0, 41, SwitchType::Switch),
        ];
        let index = SwitchIndex::new(&events).unwrap();
        assert_eq!(stats.split_at_switches("chr1", &index).unwrap(), vec![21]);
    }

    /// Each block is split only by the edges inside its own span.
    #[test]
    fn test_edges_split_separate_blocks_independently() {
        let mut stats = BlockStats::default();
        stats.add_variant(&het(0, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(10, PhasedZygosity::PhasedHet01, Some(1)));
        stats.add_variant(&het(100, PhasedZygosity::PhasedHet01, Some(2)));
        stats.add_variant(&het(120, PhasedZygosity::PhasedHet01, Some(2)));
        let index = SwitchIndex::new(&[SwitchEvent::new("chr1", 100, 121, SwitchType::Switch)]).unwrap();
        assert_eq!(stats.split_at_switches("chr1", &index).unwrap(), vec![11, 1, 1]);
    }
}
