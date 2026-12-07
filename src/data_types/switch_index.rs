
use anyhow::Context;
use coitrees::{COITree, Interval, IntervalTree};
use std::collections::HashMap;
use std::ops::Range;

use crate::phase_solver::SwitchEvent;

/// Switch events indexed by chromosome so the ones inside a block can be looked up.
pub struct SwitchIndex {
    /// Chromosome to a tree of switch edges, 0-based inclusive from the first site through the second site.
    trees: HashMap<String, COITree<(), u32>>,
}

impl SwitchIndex {
    /// Builds one interval tree per chromosome from the solver's switch events.
    /// # Arguments
    /// * `events` - switch events in any order
    /// # Errors
    /// * if a position does not fit the 32-bit interval coordinates
    pub fn new(events: &[SwitchEvent]) -> anyhow::Result<Self> {
        // an event spans its first site through its second site, and `end` is the second site plus one
        let mut intervals: HashMap<String, Vec<Interval<()>>> = HashMap::new();
        for event in events {
            let first = i32::try_from(event.start())
                .with_context(|| format!("Switch position {} on {} does not fit an interval coordinate", event.start(), event.chromosome()))?;
            let second = i32::try_from(event.end() - 1)
                .with_context(|| format!("Switch position {} on {} does not fit an interval coordinate", event.end() - 1, event.chromosome()))?;
            intervals.entry(event.chromosome().to_string()).or_default().push(Interval::new(first, second, ()));
        }

        // one tree per chromosome
        let trees = intervals.into_iter()
            .map(|(chrom, chrom_intervals)| (chrom, COITree::new(&chrom_intervals)))
            .collect();
        Ok(Self { trees })
    }

    /// Returns the switch edges that lie fully inside a span.
    /// Each edge runs from the first site up to the second site.
    /// An edge that reaches outside the span is left out.
    /// # Arguments
    /// * `chrom` - chromosome name
    /// * `first` - 0-based first position of the span, inclusive
    /// * `last` - 0-based last position of the span, inclusive
    pub fn edges_within(&self, chrom: &str, first: u64, last: u64) -> Vec<Range<u64>> {
        // a span past the interval coordinates cannot hold any edge
        let (Some(tree), Ok(query_first), Ok(query_last)) = (self.trees.get(chrom), i32::try_from(first), i32::try_from(last)) else {
            return Vec::new();
        };

        // overlapping edges are filtered down to the ones the span holds
        let mut edges = Vec::new();
        tree.query(query_first, query_last, |node| {
            if node.first >= query_first && node.last <= query_last {
                edges.push((node.first as u64)..(node.last as u64));
            }
        });
        edges
    }
}

#[cfg(test)]
mod tests {
    use std::ops::Range;

    use super::*;
    use crate::phase_solver::SwitchType;

    /// Returns the edges inside a span, ordered by start then end.
    /// # Arguments
    /// * `index` - indexed switch events
    /// * `chrom` - chromosome name
    /// * `first` - 0-based first position of the span, inclusive
    /// * `last` - 0-based last position of the span, inclusive
    fn edges(index: &SwitchIndex, chrom: &str, first: u64, last: u64) -> Vec<Range<u64>> {
        let mut found = index.edges_within(chrom, first, last);
        found.sort_unstable_by_key(|edge| (edge.start, edge.end));
        found
    }

    /// An edge inside a span runs from its first site up to its second site.
    /// An edge on another chromosome, or one that reaches outside the span, is left out.
    #[test]
    fn test_edges_within_keeps_edges_the_span_holds() {
        let events = [
            SwitchEvent::new("chr2", 0, 11, SwitchType::Switch),
            SwitchEvent::new("chr1", 0, 11, SwitchType::Switch),
            SwitchEvent::new("chr1", 10, 21, SwitchType::SwitchFlip),
            SwitchEvent::new("chr1", 15, 21, SwitchType::Switch),
            SwitchEvent::new("chr1", 0, 31, SwitchType::Switch),
        ];
        let index = SwitchIndex::new(&events).unwrap();
        assert_eq!(edges(&index, "chr1", 0, 20), vec![0..10, 10..20, 15..20]);
        assert_eq!(edges(&index, "chr1", 10, 20), vec![10..20, 15..20]);
        assert!(index.edges_within("chr3", 0, 20).is_empty());
    }

    /// A switch between two calls at the same position is an empty edge.
    #[test]
    fn test_same_position_switch_is_an_empty_edge() {
        let index = SwitchIndex::new(&[SwitchEvent::new("chr1", 5, 6, SwitchType::Switch)]).unwrap();
        assert_eq!(index.edges_within("chr1", 0, 10), vec![5..5]);
    }
}
