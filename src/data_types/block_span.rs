
use anyhow::bail;
use std::ops::Range;

/// One query phase block, from its first phased heterozygous entry to its last.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BlockSpan {
    /// 0-based position of the first phased heterozygous entry.
    first: u64,
    /// 0-based position of the last phased heterozygous entry.
    last: u64,
    /// Phased heterozygous entries in the block.
    count: u64,
}

impl BlockSpan {
    /// Starts a block at one phased heterozygous entry.
    /// # Arguments
    /// * `position` - 0-based position of the entry
    pub fn new(position: u64) -> Self {
        Self { first: position, last: position, count: 1 }
    }

    /// Extends the block to include another phased heterozygous entry.
    /// # Arguments
    /// * `position` - 0-based position of the entry
    pub fn include(&mut self, position: u64) {
        self.first = self.first.min(position);
        self.last = self.last.max(position);
        self.count += 1;
    }

    /// Merges another span of the same phase set.
    /// The outer positions are kept and the entry counts are summed.
    /// # Arguments
    /// * `other` - the span to merge in
    pub fn merge(&mut self, other: &Self) {
        self.first = self.first.min(other.first());
        self.last = self.last.max(other.last());
        self.count += other.count();
    }

    /// Returns the bases from the first entry through the last, both included.
    pub fn length(&self) -> u64 {
        self.last - self.first + 1
    }

    /// Splits the block at switch edges and returns each piece length.
    /// Each edge runs from the first site up to the second site.
    /// The span between those two sites belongs to neither piece.
    /// An empty edge is ignored.
    /// # Arguments
    /// * `cuts` - switch edges in any order, each from the first site to the second site
    /// # Errors
    /// * if two edges overlap
    pub fn piece_lengths(&self, cuts: &[Range<u64>]) -> anyhow::Result<Vec<u64>> {
        // edges in position order, so each piece is the gap between them
        let mut ordered = cuts.to_vec();
        ordered.sort_unstable_by_key(|cut| (cut.start, cut.end));

        let mut lengths = Vec::new();
        let mut cursor = self.first;
        let mut previous: Option<Range<u64>> = None;
        for cut in ordered {
            if cut.is_empty() {
                continue;
            }

            // an edge that starts inside an earlier edge overlaps it
            if let Some(earlier) = previous {
                if cut.start < earlier.end {
                    bail!("Switch edges {earlier:?} and {cut:?} overlap");
                }
            }
            previous = Some(cut.clone());

            if cut.start >= cursor {
                lengths.push(cut.start - cursor + 1);
            }
            if cut.end > cursor {
                cursor = cut.end;
            }
        }
        if self.last >= cursor {
            lengths.push(self.last - cursor + 1);
        }
        Ok(lengths)
    }

    // getters
    pub fn first(&self) -> u64 { self.first }
    pub fn last(&self) -> u64 { self.last }
    pub fn count(&self) -> u64 { self.count }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A new span is one entry, and include grows the outer positions and the count.
    #[test]
    fn test_include_grows_the_outer_positions() {
        let mut span = BlockSpan::new(10);
        assert_eq!(span.first(), 10);
        assert_eq!(span.last(), 10);
        assert_eq!(span.count(), 1);
        assert_eq!(span.length(), 1);

        span.include(4);
        span.include(12);
        assert_eq!(span.first(), 4);
        assert_eq!(span.last(), 12);
        assert_eq!(span.count(), 3);
        assert_eq!(span.length(), 9);
    }

    /// Merging two spans keeps the outer positions and sums the entry counts.
    #[test]
    fn test_merge_takes_the_outer_span() {
        let mut left = BlockSpan::new(10);
        left.include(30);
        let mut right = BlockSpan::new(5);
        right.include(12);
        left.merge(&right);
        assert_eq!(left.first(), 5);
        assert_eq!(left.last(), 30);
        assert_eq!(left.count(), 4);
        assert_eq!(right.count(), 2);
    }

    /// An empty edge is ignored, a switch drops the span between its sites, and a flip leaves the middle site as length 1.
    #[test]
    fn test_piece_lengths_skip_empty_edges_and_split() {
        let mut span = BlockSpan::new(0);
        span.include(10);
        span.include(20);
        assert_eq!(span.piece_lengths(&[]).unwrap(), vec![21]);
        assert_eq!(span.piece_lengths(&[5..5, 20..20]).unwrap(), vec![21]);
        assert_eq!(span.piece_lengths(&[std::ops::Range { start: 10, end: 0 }, 0..10]).unwrap(), vec![1, 11]);
        assert_eq!(span.piece_lengths(&[10..20, 0..10]).unwrap(), vec![1, 1, 1]);
    }

    /// Overlapping edges are an error, including one edge contained by another.
    #[test]
    fn test_overlapping_cuts_are_an_error() {
        let mut span = BlockSpan::new(0);
        span.include(40);
        assert_eq!(span.piece_lengths(&[15..30, 10..20]).unwrap_err().to_string(), "Switch edges 10..20 and 15..30 overlap");
        assert_eq!(span.piece_lengths(&[10..30, 15..20]).unwrap_err().to_string(), "Switch edges 10..30 and 15..20 overlap");
    }
}
