
use anyhow::{bail, ensure};
use indexmap::IndexMap;
use itertools::Itertools;
use rustc_hash::FxHashMap;
use serde::Serialize;
use std::ops::AddAssign;

use crate::data_types::loaded_variant::LoadedVariant;
use crate::data_types::multi_region::MultiRegion;
use crate::data_types::phase_enums::PhasedZygosity;
use crate::data_types::summary_metrics::SummaryMetrics;
use crate::data_types::variants::Variant;

/// Default distance window, 2.5 Mbp.
pub const DEFAULT_MAX_WINDOW_LENGTH: u64 = 2_500_000;

/// Scores one region from its truth and query variants.
/// Truth is input 0 and query is input 1.
/// The variants are ordered first, then joined, then scored inside the window.
/// The returned score carries the account, the pair metrics, and each state change.
/// This is the main entry point for phase scoring.
/// # Arguments
/// * `region` - region with truth as input 0 and query as input 1, ordered in place
/// * `max_window_length` - inclusive distance cutoff
/// # Errors
/// * if the join fails, see `join_phased_variants`
/// * if scoring fails, see `score_phase_window`
pub fn score_phase_region(region: &mut MultiRegion, max_window_length: u64) -> anyhow::Result<PhaseScore> {
    // order the variants by position and allele so the join can match them
    sort_region_variants(region);

    // join the two inputs, count switches inside each phase block, then score the pairs inside the window
    let (vertices, account) = join_phased_variants(region)?;
    let switches = count_switches(region.coordinates().chrom(), &vertices);
    let metrics = score_phase_window(&vertices, max_window_length)?;
    Ok(PhaseScore::new(account, metrics, switches))
}

/// Whether a query genotype has the same orientation as the truth genotype.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum PhaseMatch {
    /// Truth and query zygosities are equal.
    Match,
    /// Truth and query zygosities differ.
    Mismatch,
}

impl PhaseMatch {
    /// Returns the other state.
    fn other(self) -> Self {
        match self {
            PhaseMatch::Match => PhaseMatch::Mismatch,
            PhaseMatch::Mismatch => PhaseMatch::Match,
        }
    }

    /// Compares two phased heterozygous zygosities.
    /// # Arguments
    /// * `truth` - phased truth zygosity
    /// * `query` - phased query zygosity
    fn from_zygosities(truth: PhasedZygosity, query: PhasedZygosity) -> anyhow::Result<Self> {
        // ensure the zygosities are valid
        ensure!(truth.is_heterozygous() && truth.is_phased(), "truth zygosity must be heterozygous and phased");
        ensure!(query.is_heterozygous() && query.is_phased(), "query zygosity must be heterozygous and phased");

        // return the match state
        Ok(if truth == query {
            PhaseMatch::Match
        } else {
            PhaseMatch::Mismatch
        })
    }
}

/// Counts of `PhaseMatch` states inside one truth-block and query-block pair.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct MatchCounts {
    /// Count of matches.
    matched: u64,
    /// Count of mismatches.
    mismatched: u64,
}

impl MatchCounts {
    /// Returns the count for `state`.
    fn state_count(self, state: PhaseMatch) -> u64 {
        match state {
            PhaseMatch::Match => self.matched,
            PhaseMatch::Mismatch => self.mismatched,
        }
    }

    /// Returns the count for the other state.
    fn other_state_count(self, state: PhaseMatch) -> u64 {
        self.state_count(state.other())
    }

    /// Returns the sum of both states.
    fn total(self) -> u64 {
        self.matched + self.mismatched
    }

    /// Adds one observation of `state`.
    fn add(&mut self, state: PhaseMatch) {
        match state {
            PhaseMatch::Match => self.matched += 1,
            PhaseMatch::Mismatch => self.mismatched += 1,
        }
    }

    /// Removes one observation of `state`.
    /// # Panics
    /// * if that state's count is already zero
    fn remove(&mut self, state: PhaseMatch) {
        match state {
            PhaseMatch::Match => self.matched -= 1,
            PhaseMatch::Mismatch => self.mismatched -= 1,
        }
    }
}

/// One exact-matched heterozygous site that the truth has phased.
struct PhaseVertex {
    /// Position of the vertex along the reference genome.
    position: u64,
    /// Truth block ID, or `None` when the truth PS is not specified.
    truth_block: Option<u64>,
    /// Query block and match state, or `None` when the query genotype is unphased.
    /// (query block ID, phase match state)
    query: Option<(Option<u64>, PhaseMatch)>,
}

impl PhaseVertex {
    fn new(position: u64, truth_block: Option<u64>, query: Option<(Option<u64>, PhaseMatch)>) -> Self {
        Self { position, truth_block, query }
    }

    // getters
    fn position(&self) -> u64 {
        self.position
    }

    fn truth_block(&self) -> Option<u64> {
        self.truth_block
    }

    fn query(&self) -> Option<(Option<u64>, PhaseMatch)> {
        self.query
    }
}

/// Variant counts from the exact-match join.
/// Every loaded variant is in exactly one bucket on its own side.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct PhaseAccount {
    /// Truth variants passed into the join.
    truth_loaded: u64,
    /// Query variants passed into the join.
    query_loaded: u64,

    /// Truth variants with no allele match in the query.
    truth_unmatched: u64,
    /// Query variants with no allele match in the truth.
    query_unmatched: u64,

    /// Matched truth and query variants that are both homozygous.
    dropped_both_homozygous: u64,
    /// Matched truth and query variants where the truth is heterozygous and the query is homozygous.
    truth_het_query_hom: u64,
    /// Matched truth and query variants where the truth is homozygous and the query is heterozygous.
    truth_hom_query_het: u64,
    /// Matched truth and query variants that are both heterozygous and whose truth genotype is not phased.
    truth_unphased: u64,

    /// Truth variants from a matched heterozygous pair with a phased truth genotype.
    /// These enter the window pass.
    scored: u64,
    /// Query variants from a scored pair with a phased query genotype.
    /// Each is a true positive or a false positive depending on orientation.
    scored_query_phased: u64,
    /// Query variants from a scored pair with an unphased query genotype.
    /// These are always false negatives.
    scored_query_unphased: u64,
}

/// Whether a state change is a leftover switch or one edge of a flip.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, strum_macros::Display)]
#[serde(rename_all = "lowercase")]
pub enum SwitchType {
    /// A state change that was not paired into a flip.
    #[strum(serialize = "switch")]
    Switch,
    /// One edge of a flip.
    #[strum(serialize = "switchflip")]
    SwitchFlip,
}

/// One state change between two neighboring phased variants that share a truth block and a query block.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct SwitchEvent {
    /// Chromosome of the two variants.
    chromosome: String,
    /// 0-based position of the first variant, inclusive.
    start: u64,
    /// 0-based position of the second variant plus one, so the interval includes its anchor base.
    end: u64,
    /// Whether this change is a leftover switch or one edge of a flip.
    switch_type: SwitchType,
}

impl SwitchEvent {
    /// Builds one record for a state change.
    /// # Arguments
    /// * `chromosome` - chromosome of the two variants
    /// * `start` - 0-based position of the first variant
    /// * `end` - 0-based position of the second variant plus one
    /// * `switch_type` - leftover switch or one edge of a flip
    pub fn new(chromosome: &str, start: u64, end: u64, switch_type: SwitchType) -> Self {
        Self { chromosome: chromosome.to_string(), start, end, switch_type }
    }

    // getters
    pub fn chromosome(&self) -> &str { &self.chromosome }
    pub fn start(&self) -> u64 { self.start }
    pub fn end(&self) -> u64 { self.end }
    pub fn switch_type(&self) -> SwitchType { self.switch_type }
}

// implements `+=` from an owned account by forwarding to the borrowed form
impl AddAssign for PhaseAccount {
    fn add_assign(&mut self, rhs: Self) {
        self.add_assign(&rhs);
    }
}

// implements the `+=` operator so we can accumulate our results across regions
impl AddAssign<&Self> for PhaseAccount {
    fn add_assign(&mut self, rhs: &Self) {
        self.truth_loaded += rhs.truth_loaded;
        self.query_loaded += rhs.query_loaded;
        self.truth_unmatched += rhs.truth_unmatched;
        self.query_unmatched += rhs.query_unmatched;
        self.dropped_both_homozygous += rhs.dropped_both_homozygous;
        self.truth_het_query_hom += rhs.truth_het_query_hom;
        self.truth_hom_query_het += rhs.truth_hom_query_het;
        self.truth_unphased += rhs.truth_unphased;
        self.scored += rhs.scored;
        self.scored_query_phased += rhs.scored_query_phased;
        self.scored_query_unphased += rhs.scored_query_unphased;
    }
}

impl PhaseAccount {
    /// Returns true when each side's buckets sum to the number of loaded variants.
    /// These conditions must hold for this to be valid:
    /// * the truth sum matches the stored value
    /// * the query sum matches the stored value
    /// * the scored count matches the sum of the scored query phased and unphased counts
    pub fn identities_hold(&self) -> bool {
        // calculate the sums of the buckets
        let truth = self.truth_unmatched + self.dropped_both_homozygous
            + self.truth_het_query_hom + self.truth_hom_query_het + self.truth_unphased + self.scored;
        let query = self.query_unmatched + self.dropped_both_homozygous
            + self.truth_het_query_hom + self.truth_hom_query_het + self.truth_unphased + self.scored_query_phased + self.scored_query_unphased;
        
        truth == self.truth_loaded
            && query == self.query_loaded
            && self.scored == self.scored_query_phased + self.scored_query_unphased
    }

    // getters
    pub fn truth_loaded(&self) -> u64 { self.truth_loaded }
    pub fn query_loaded(&self) -> u64 { self.query_loaded }
    pub fn truth_unmatched(&self) -> u64 { self.truth_unmatched }
    pub fn query_unmatched(&self) -> u64 { self.query_unmatched }
    pub fn dropped_both_homozygous(&self) -> u64 { self.dropped_both_homozygous }
    pub fn truth_het_query_hom(&self) -> u64 { self.truth_het_query_hom }
    pub fn truth_hom_query_het(&self) -> u64 { self.truth_hom_query_het }
    pub fn truth_unphased(&self) -> u64 { self.truth_unphased }
    pub fn scored(&self) -> u64 { self.scored }
    pub fn scored_query_phased(&self) -> u64 { self.scored_query_phased }
    pub fn scored_query_unphased(&self) -> u64 { self.scored_query_unphased }
}

/// Switch and flip counts, with the state changes behind them.
/// A run of `k` consecutive state changes is `k / 2` flips and `k % 2` switches, paired from the left.
#[derive(Clone, Debug, Default)]
pub struct PhaseSwitches {
    /// State changes left after pairing flips from the left of each run.
    switches: u64,
    /// Runs of two state changes that enclose one variant, paired from the left.
    flips: u64,
    /// State changes in position order.
    events: Vec<SwitchEvent>,
}

impl PhaseSwitches {
    /// Builds the counts from their parts.
    /// # Arguments
    /// * `switches` - leftover switches
    /// * `flips` - paired flips
    /// * `events` - state changes in position order
    pub fn new(switches: u64, flips: u64, events: Vec<SwitchEvent>) -> Self {
        Self { switches, flips, events }
    }

    /// Returns the number of state changes, `switches + 2 * flips`.
    pub fn switchflips(&self) -> u64 {
        self.switches + 2 * self.flips
    }

    // getters
    pub fn switches(&self) -> u64 { self.switches }
    pub fn flips(&self) -> u64 { self.flips }
    pub fn events(&self) -> &[SwitchEvent] { &self.events }
}

// implements `+=` from an owned count by forwarding to the borrowed form
impl AddAssign for PhaseSwitches {
    fn add_assign(&mut self, rhs: Self) {
        self.add_assign(&rhs);
    }
}

// implements the `+=` operator so chromosome totals keep the events in region order
impl AddAssign<&Self> for PhaseSwitches {
    fn add_assign(&mut self, rhs: &Self) {
        self.switches += rhs.switches;
        self.flips += rhs.flips;
        self.events.extend(rhs.events.iter().cloned());
    }
}

/// The account, pair metrics, and switch counts from scoring one region or a whole chromosome.
#[derive(Clone, Debug, Default)]
pub struct PhaseScore {
    /// Variant buckets from the exact-match join.
    account: PhaseAccount,
    /// Pairwise true positives, false positives, and false negatives.
    metrics: SummaryMetrics,
    /// Switch and flip counts from the phased variants, with their state changes.
    switches: PhaseSwitches,
}

impl PhaseScore {
    /// Builds a score from its three parts.
    /// # Arguments
    /// * `account` - variant buckets from the exact-match join
    /// * `metrics` - pairwise true positives, false positives, and false negatives
    /// * `switches` - switch and flip counts with their state changes
    pub fn new(account: PhaseAccount, metrics: SummaryMetrics, switches: PhaseSwitches) -> Self {
        Self { account, metrics, switches }
    }

    // getters
    pub fn account(&self) -> &PhaseAccount { &self.account }
    pub fn metrics(&self) -> &SummaryMetrics { &self.metrics }
    pub fn switches(&self) -> &PhaseSwitches { &self.switches }
}

// implements `+=` from an owned score by forwarding to the borrowed form
impl AddAssign for PhaseScore {
    fn add_assign(&mut self, rhs: Self) {
        self.add_assign(&rhs);
    }
}

// implements the `+=` operator so chromosome totals can accumulate across regions
impl AddAssign<&Self> for PhaseScore {
    fn add_assign(&mut self, rhs: &Self) {
        self.account += &rhs.account;
        self.metrics += &rhs.metrics;
        self.switches += &rhs.switches;
    }
}

/// Orders each input's variants by position, then allele sequences.
/// The sort is stable, so identical alleles keep the order they were loaded.
/// # Arguments
/// * `region` - region whose variants are ordered in place
fn sort_region_variants(region: &mut MultiRegion) {
    for input in region.variants_mut() {
        input.sort_by(|left, right| allele_key(left.variant()).cmp(&allele_key(right.variant())));
    }
}

/// Joins truth and query variants that have the same position and alleles.
/// Truth is input 0 and query is input 1.
/// Both inputs must already be ordered by position, then allele sequences.
/// Only heterozygous pairs with a phased truth genotype become vertices.
/// # Arguments
/// * `region` - region with truth as input 0 and query as input 1, both in that order
/// # Errors
/// * if the region does not have exactly two inputs
/// * if either input is not in that order
/// * if a matched pair has a zygosity other than heterozygous or homozygous
fn join_phased_variants(region: &MultiRegion) -> anyhow::Result<(Vec<PhaseVertex>, PhaseAccount)> {
    // truth is input 0 and query is input 1
    let variants = region.variants();
    ensure!(
        variants.len() == 2,
        "Phase scoring needs a truth and a query input, found {} input vectors", variants.len()
    );
    let truth = &variants[0];
    let query = &variants[1];

    // verify they are already sorted by position and alleles
    ensure!(
        truth.windows(2).all(|pair| allele_key(pair[0].variant()) <= allele_key(pair[1].variant())),
        "truth variants are not sorted by position and allele"
    );
    ensure!(
        query.windows(2).all(|pair| allele_key(pair[0].variant()) <= allele_key(pair[1].variant())),
        "query variants are not sorted by position and allele"
    );

    // initialize the account and vertices
    let mut account = PhaseAccount {
        truth_loaded: truth.len() as u64,
        query_loaded: query.len() as u64,
        ..PhaseAccount::default()
    };

    let mut vertices = Vec::new();
    let mut truth_index = 0;
    let mut query_index = 0;
    while truth_index < truth.len() && query_index < query.len() {
        let order = allele_key(truth[truth_index].variant()).cmp(&allele_key(query[query_index].variant()));
        match order {
            std::cmp::Ordering::Less => {
                // the truth variant is before the query variant, so it is unmatched truth variant
                account.truth_unmatched += 1;
                truth_index += 1;
            },
            std::cmp::Ordering::Greater => {
                // the query variant is before the truth variant, so it is unmatched query variant
                account.query_unmatched += 1;
                query_index += 1;
            },
            std::cmp::Ordering::Equal => {
                // the truth and query variants have the same position and alleles, so they are a match
                if let Some(vertex) = classify_match(&truth[truth_index], &query[query_index], &mut account)? {
                    vertices.push(vertex);
                }
                truth_index += 1;
                query_index += 1;
            },
        }
    }

    // we are at the end of one input, so the remaining variants are unmatched
    account.truth_unmatched += (truth.len() - truth_index) as u64;
    account.query_unmatched += (query.len() - query_index) as u64;

    Ok((vertices, account))
}

/// Scores pairwise phase relationships inside `max_window_length`.
/// A pair counts when the distance between its positions is at most the window.
/// # Arguments
/// * `vertices` - scored variants, sorted by position
/// * `max_window_length` - inclusive distance cutoff
/// # Errors
/// * if `vertices` are not sorted by position
fn score_phase_window(vertices: &[PhaseVertex], max_window_length: u64) -> anyhow::Result<SummaryMetrics> {
    let mut truth_count: FxHashMap<Option<u64>, u64> = FxHashMap::default();
    let mut cells: FxHashMap<(Option<u64>, Option<u64>), MatchCounts> = FxHashMap::default();
    let mut window_start = 0;
    let mut true_positives = 0;
    let mut false_positives = 0;
    let mut false_negatives = 0;

    for window_end in 0..vertices.len() {
        let position = vertices[window_end].position();

        // drop variants that have fallen behind the new end
        while window_start < window_end {
            let distance = position.checked_sub(vertices[window_start].position())
                .ok_or_else(|| anyhow::anyhow!("phase vertices are not sorted by position"))?;
            if distance <= max_window_length {
                break;
            }
            remove_vertex(&vertices[window_start], &mut truth_count, &mut cells);
            window_start += 1;
        }

        // score the new variant against the variants that remain
        let defined = truth_count.get(&vertices[window_end].truth_block()).copied().unwrap_or(0);
        match vertices[window_end].query() {
            None => false_negatives += defined,
            Some((query_block, state)) => {
                let counts = cells.get(&(vertices[window_end].truth_block(), query_block)).copied().unwrap_or_default();
                true_positives += counts.state_count(state);
                false_positives += counts.other_state_count(state);
                false_negatives += defined - counts.total();
            },
        }
        add_vertex(&vertices[window_end], &mut truth_count, &mut cells);
    }

    Ok(SummaryMetrics::new(true_positives, false_negatives, true_positives, false_positives))
}

/// Combines the regions of each chromosome into one region.
/// A combined region keeps the first region's id and spans from the first start to the last end.
/// Regions must be in BED order, so each chromosome's regions are next to each other and in position order.
/// # Arguments
/// * `regions` - regions in BED order, with the same number of inputs
/// # Errors
/// * if two regions on one chromosome have a different number of inputs
pub fn collapse_regions_by_chromosome(regions: Vec<MultiRegion>) -> anyhow::Result<Vec<MultiRegion>> {
    let mut collapsed: Vec<MultiRegion> = Vec::new();
    for region in regions {
        // a new chromosome starts a new region
        let same_chromosome = collapsed.last()
            .is_some_and(|last| last.coordinates().chrom() == region.coordinates().chrom());
        if !same_chromosome {
            collapsed.push(region);
            continue;
        }

        // otherwise extend the previous region with this one
        let (_region_id, coordinates, variants) = region.into_parts();
        let (region_id, mut merged_coordinates, mut merged_variants) = collapsed.pop()
            .expect("a previous region was checked")
            .into_parts();
        ensure!(
            merged_variants.len() == variants.len(),
            "Regions on {} have a different number of inputs", merged_coordinates.chrom()
        );
        merged_coordinates.extend_start(coordinates.start());
        merged_coordinates.extend_end(coordinates.end());
        for (merged, input) in merged_variants.iter_mut().zip(variants) {
            merged.extend(input);
        }
        collapsed.push(MultiRegion::new(region_id, merged_coordinates, merged_variants)?);
    }
    Ok(collapsed)
}

/// Compares position, then both allele sequences.
fn allele_key(variant: &Variant) -> (u64, &[u8], &[u8]) {
    (variant.position(), variant.allele0(), variant.allele1())
}

/// Puts one matched pair into an account bucket, and returns a vertex when the pair is scored.
fn classify_match(
    truth: &LoadedVariant,
    query: &LoadedVariant,
    account: &mut PhaseAccount,
) -> anyhow::Result<Option<PhaseVertex>> {
    // truth variant indicators
    let truth_zygosity = truth.zygosity();
    let truth_block = truth.phase_set();
    let truth_het = truth_zygosity.is_heterozygous();
    let truth_hom = truth_zygosity.is_homozygous();
    let position = truth.variant().position();

    // query variant indicators
    let query_zygosity = query.zygosity();
    let query_block = query.phase_set();
    let query_het = query_zygosity.is_heterozygous();
    let query_hom = query_zygosity.is_homozygous();

    // classify the pair
    if truth_hom && query_hom {
        account.dropped_both_homozygous += 1;
    } else if truth_het && query_hom {
        account.truth_het_query_hom += 1;
    } else if truth_hom && query_het {
        account.truth_hom_query_het += 1;
    } else if truth_het && query_het && !truth_zygosity.is_phased() {
        account.truth_unphased += 1;
    } else if truth_het && query_het && truth_zygosity.is_phased() {
        // the truth and query variants are hets, and at least truth is phased so it gets scores
        account.scored += 1;

        // handle conditions based on query phase
        let query_state = if query_zygosity.is_phased() {
            account.scored_query_phased += 1;

            Some((query_block, PhaseMatch::from_zygosities(truth_zygosity, query_zygosity)?))
        } else {
            account.scored_query_unphased += 1;
            None
        };

        // return the vertex since there was a score applied
        return Ok(Some(PhaseVertex::new(position, truth_block, query_state)));
    } else {
        bail!("unsupported zygosity pair: truth={truth_zygosity:?} query={query_zygosity:?}");
    }
    Ok(None)
}

/// Adds a vertex to the rolling block counts.
fn add_vertex(
    vertex: &PhaseVertex,
    truth_count: &mut FxHashMap<Option<u64>, u64>,
    cells: &mut FxHashMap<(Option<u64>, Option<u64>), MatchCounts>,
) {
    *truth_count.entry(vertex.truth_block()).or_default() += 1;
    if let Some((query_block, state)) = vertex.query() {
        cells.entry((vertex.truth_block(), query_block)).or_default().add(state);
    }
}

/// Removes a vertex from the rolling block counts.
fn remove_vertex(
    vertex: &PhaseVertex,
    truth_count: &mut FxHashMap<Option<u64>, u64>,
    cells: &mut FxHashMap<(Option<u64>, Option<u64>), MatchCounts>,
) {
    let count = truth_count.get_mut(&vertex.truth_block()).expect("truth block count missing during eviction");
    *count -= 1;
    if *count == 0 {
        truth_count.remove(&vertex.truth_block());
    }
    if let Some((query_block, state)) = vertex.query() {
        let cell = cells.get_mut(&(vertex.truth_block(), query_block)).expect("phase cell missing during eviction");
        cell.remove(state);
        if cell.total() == 0 {
            cells.remove(&(vertex.truth_block(), query_block));
        }
    }
}

/// Counts switches and flips inside each shared truth and query phase block.
/// A run of `k` consecutive state changes becomes `k / 2` flips and `k % 2` switches, greedily paired from the left.
/// Unphased query sites are omitted, so they neither form nor break a change.
/// The returned events are ordered by start position.
/// # Arguments
/// * `chromosome` - chromosome written onto each event
/// * `vertices` - scored variants in position order
fn count_switches(chromosome: &str, vertices: &[PhaseVertex]) -> PhaseSwitches {
    // one phase block's phased sites, as (position, match state), in position order
    type BlockSites = Vec<(u64, PhaseMatch)>;

    // group phased sites by the blocks they share, keeping position order
    let mut phase_blocks: IndexMap<(Option<u64>, Option<u64>), BlockSites> = IndexMap::new();
    for vertex in vertices {
        if let Some((query_block, state)) = vertex.query() {
            phase_blocks.entry((vertex.truth_block(), query_block))
                .or_default()
                .push((vertex.position(), state));
        }
    }

    // build our counters
    let mut switch_count = 0;
    let mut flip_count = 0;
    let mut events = Vec::new();

    // go through each phase block group independently
    for sites in phase_blocks.values() {
        // collect the edges, which tell us if there is a state change or not
        let state_changes = sites.windows(2)
            .map(|pair| {
            // (position of the first site, position of the second site, whether the two states differ)
            (pair[0].0, pair[1].0, pair[0].1 != pair[1].1)
        });

        // group the state changes into runs of the same change state
        for (changed, run) in &state_changes.chunk_by(|&(_, _, changed)| changed) {
            if !changed {
                // any runs that are the same have no switches or flips
                continue;
            }

            // collect the (start pos, end pos, state delta) runs
            let run: Vec<(u64, u64, bool)> = run.collect();
            
            // count the flips and switches by length
            let flips = run.len() / 2;
            flip_count += flips as u64;
            switch_count += (run.len() % 2) as u64;

            // iterate over each edge
            for (edge, (first, second, _)) in run.iter().enumerate() {
                let switch_type = if edge < flips * 2 {
                    // the first 2*flip edges are all part of a flip
                    SwitchType::SwitchFlip
                } else {
                    // the last 0 or 1 edge is a switch
                    SwitchType::Switch
                };

                // add the event
                events.push(SwitchEvent::new(chromosome, *first, *second + 1, switch_type));
            }
        }
    }

    // events from different blocks can interleave along the chromosome
    events.sort_by_key(|event| (event.start(), event.end()));
    PhaseSwitches::new(switch_count, flip_count, events)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data_types::phase_enums::PhasedZygosity;

    /// Builds a heterozygous SNV with the given zygosity and phase set.
    /// # Arguments
    /// * `position` - 0-based position
    /// * `zygosity` - genotype zygosity
    /// * `phase_set` - phase-set id, or `None` when the record had none
    fn het(position: u64, zygosity: PhasedZygosity, phase_set: Option<u64>) -> LoadedVariant {
        LoadedVariant::new(Variant::new_snv(0, position, b"A".to_vec(), b"C".to_vec()).unwrap(), zygosity, phase_set)
    }

    /// Builds a homozygous-alternate SNV at `position`.
    /// # Arguments
    /// * `position` - 0-based position
    fn hom(position: u64) -> LoadedVariant {
        LoadedVariant::new(Variant::new_snv(0, position, b"A".to_vec(), b"C".to_vec()).unwrap(), PhasedZygosity::HomozygousAlternate, None)
    }

    /// Joins a truth list and a query list by placing them in one region.
    /// # Arguments
    /// * `truth` - loaded truth variants, in allele order
    /// * `query` - loaded query variants, in allele order
    fn join_inputs(truth: Vec<LoadedVariant>, query: Vec<LoadedVariant>) -> anyhow::Result<(Vec<PhaseVertex>, PhaseAccount)> {
        let region = MultiRegion::new(
            0, crate::data_types::coordinates::Coordinates::new("chr1".to_string(), 0, 1),
            vec![truth, query],
        )?;
        join_phased_variants(&region)
    }

    /// Builds a heterozygous SNV whose alleles do not match `het`.
    /// # Arguments
    /// * `position` - 0-based position
    /// * `zygosity` - genotype zygosity
    fn other_het(position: u64, zygosity: PhasedZygosity) -> LoadedVariant {
        LoadedVariant::new(Variant::new_snv(0, position, b"A".to_vec(), b"G".to_vec()).unwrap(), zygosity, Some(1))
    }

    /// Scores a hand-built vertex list with a large window.
    /// # Arguments
    /// * `vertices` - variants already in position order
    fn score_all(vertices: &[PhaseVertex]) -> SummaryMetrics {
        score_phase_window(vertices, u64::MAX).unwrap()
    }

    /// One variant has no pairs, so every ratio is absent.
    #[test]
    fn test_one_variant_has_no_pairs() {
        let metrics = score_all(&[PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match)))]);
        assert_eq!(metrics, SummaryMetrics::new(0, 0, 0, 0));
        assert_eq!(metrics.recall(), None);
        assert_eq!(metrics.precision(), None);
        assert_eq!(metrics.f1(), None);
    }

    /// Two variants in the same blocks with the same orientation are one true positive.
    #[test]
    fn test_two_matching_variants() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Match))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(1, 0, 1, 0));
    }

    /// Flipping both query genotypes leaves the pair a true positive.
    #[test]
    fn test_global_flip() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Mismatch))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Mismatch))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(1, 0, 1, 0));
    }

    /// Flipping one query genotype makes the pair a false positive.
    #[test]
    fn test_relative_flip() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Mismatch))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(0, 0, 0, 1));
    }

    /// Three matches are three true positives, and one mismatch among them is one true positive and two false positives.
    #[test]
    fn test_three_variants_match_and_mismatch() {
        let all_match = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(20, Some(1), Some((Some(1), PhaseMatch::Match))),
        ]);
        assert_eq!(all_match, SummaryMetrics::new(3, 0, 3, 0));

        let middle = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Mismatch))),
            PhaseVertex::new(20, Some(1), Some((Some(1), PhaseMatch::Match))),
        ]);
        assert_eq!(middle, SummaryMetrics::new(1, 0, 1, 2));
    }

    /// `same` and `other` follow the enum, and removing the last observation empties the cell.
    #[test]
    fn test_match_counts_same_other_and_removal() {
        let mut counts = MatchCounts::default();
        counts.add(PhaseMatch::Match);
        counts.add(PhaseMatch::Match);
        counts.add(PhaseMatch::Mismatch);
        assert_eq!(counts.state_count(PhaseMatch::Match), 2);
        assert_eq!(counts.other_state_count(PhaseMatch::Match), 1);
        assert_eq!(counts.state_count(PhaseMatch::Mismatch), 1);
        assert_eq!(counts.other_state_count(PhaseMatch::Mismatch), 2);

        counts.remove(PhaseMatch::Mismatch);
        counts.remove(PhaseMatch::Match);
        counts.remove(PhaseMatch::Match);
        assert_eq!(counts.total(), 0);
    }

    /// An unphased query variant between two phased variants adds two false negatives and keeps the outer true positive.
    #[test]
    fn test_middle_query_unphased() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), None),
            PhaseVertex::new(20, Some(1), Some((Some(1), PhaseMatch::Match))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(1, 2, 1, 0));
    }

    /// A query block switch on one truth block makes the cross-block pairs false negatives.
    #[test]
    fn test_query_block_switch() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(20, Some(1), Some((Some(2), PhaseMatch::Match))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(1, 2, 1, 0));
    }

    /// Pairs that cross truth blocks are not truth-defined, so they are not false negatives.
    #[test]
    fn test_truth_block_switch_is_excluded() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(20, Some(2), Some((Some(1), PhaseMatch::Match))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(1, 0, 1, 0));
    }

    /// Interleaved query blocks on one truth block score only the two within-block pairs.
    #[test]
    fn test_overlapping_query_blocks() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(2), PhaseMatch::Match))),
            PhaseVertex::new(20, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(30, Some(1), Some((Some(2), PhaseMatch::Match))),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(2, 4, 2, 0));
    }

    /// A pair is included when its distance is equal to the window and excluded when it is one longer.
    #[test]
    fn test_window_boundary() {
        let vertices = [
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(1000, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(2500, Some(1), Some((Some(1), PhaseMatch::Match))),
        ];
        assert_eq!(score_phase_window(&vertices, 1500).unwrap(), SummaryMetrics::new(2, 0, 2, 0));
        assert_eq!(score_phase_window(&vertices, 1499).unwrap(), SummaryMetrics::new(1, 0, 1, 0));
    }

    /// Pairs on either side of a gap are true positives, and the pairs across the gap are excluded.
    #[test]
    fn test_eviction_across_a_gap() {
        let vertices = [
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(100_000, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(100_010, Some(1), Some((Some(1), PhaseMatch::Match))),
        ];
        assert_eq!(score_phase_window(&vertices, 50).unwrap(), SummaryMetrics::new(2, 0, 2, 0));
    }

    /// Three query-unphased variants have three false negatives and no precision.
    #[test]
    fn test_all_query_unphased() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), None),
            PhaseVertex::new(10, Some(1), None),
            PhaseVertex::new(20, Some(1), None),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(0, 3, 0, 0));
        assert_eq!(metrics.recall(), Some(0.0));
        assert_eq!(metrics.precision(), None);
        assert_eq!(metrics.f1(), None);
    }

    /// A zero true-positive count with both error classes present has an F1 of zero.
    #[test]
    fn test_zero_true_positives_with_both_errors() {
        let metrics = score_all(&[
            PhaseVertex::new(0, Some(1), Some((Some(1), PhaseMatch::Match))),
            PhaseVertex::new(10, Some(1), Some((Some(1), PhaseMatch::Mismatch))),
            PhaseVertex::new(20, Some(1), None),
        ]);
        assert_eq!(metrics, SummaryMetrics::new(0, 2, 0, 1));
        assert_eq!(metrics.recall(), Some(0.0));
        assert_eq!(metrics.precision(), Some(0.0));
        assert_eq!(metrics.f1(), Some(0.0));
    }

    /// The linear pass matches a direct pair loop across random blocks and windows.
    #[test]
    fn test_random_windows_match_brute_force() {
        let mut state: u64 = 0x0F1E_2D3C_4B5A_6978;
        let mut next = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; state };
        let mut position = 0;
        let mut vertices = Vec::new();
        for _ in 0..48 {
            position += next() % 25;
            let truth_block = Some(next() % 3);
            let query = if next() % 5 == 0 {
                None
            } else {
                let state = if next() % 2 == 0 { PhaseMatch::Match } else { PhaseMatch::Mismatch };
                Some((Some(next() % 4), state))
            };
            vertices.push(PhaseVertex::new(position, truth_block, query));
        }

        for window in [0, 1, 10, 40, u64::MAX] {
            assert_eq!(score_phase_window(&vertices, window).unwrap(), brute_force(&vertices, window));
        }
    }

    /// Counts every pair directly.
    /// # Arguments
    /// * `vertices` - variants in position order
    /// * `max_window_length` - inclusive distance cutoff
    fn brute_force(vertices: &[PhaseVertex], max_window_length: u64) -> SummaryMetrics {
        let mut true_positives = 0;
        let mut false_positives = 0;
        let mut false_negatives = 0;
        for left in 0..vertices.len() {
            for right in (left + 1)..vertices.len() {
                let distance = vertices[right].position() - vertices[left].position();
                if distance > max_window_length || vertices[left].truth_block() != vertices[right].truth_block() {
                    continue;
                }
                match (vertices[left].query(), vertices[right].query()) {
                    (Some((left_block, left_state)), Some((right_block, right_state))) if left_block == right_block => {
                        if left_state == right_state {
                            true_positives += 1;
                        } else {
                            false_positives += 1;
                        }
                    },
                    _ => false_negatives += 1,
                }
            }
        }
        SummaryMetrics::new(true_positives, false_negatives, true_positives, false_positives)
    }

    /// Variants that are not ordered by position and allele are rejected.
    #[test]
    fn test_join_rejects_unsorted_variants() {
        let truth = vec![
            het(5, PhasedZygosity::PhasedHet01, Some(1)),
            het(4, PhasedZygosity::PhasedHet01, Some(1)),
        ];
        assert!(join_inputs(truth, vec![]).is_err());
    }

    /// Alleles at one position are ordered so the two inputs can be paired.
    #[test]
    fn test_sort_region_variants_orders_alleles() {
        let mut region = MultiRegion::new(
            0, crate::data_types::coordinates::Coordinates::new("chr1".to_string(), 0, 10),
            vec![
                vec![
                    other_het(5, PhasedZygosity::PhasedHet01),
                    het(5, PhasedZygosity::PhasedHet01, Some(1)),
                ],
                vec![
                    het(5, PhasedZygosity::PhasedHet01, Some(1)),
                    other_het(5, PhasedZygosity::PhasedHet10),
                ],
            ],
        ).unwrap();
        sort_region_variants(&mut region);
        let (vertices, account) = join_phased_variants(&region).unwrap();
        assert_eq!(vertices.len(), 2);
        assert_eq!(account.scored(), 2);
        assert_eq!(account.truth_unmatched(), 0);
        assert!(account.identities_hold());
    }

    /// Identical alleles and phased heterozygous genotypes are scored, and a flip is a mismatch.
    #[test]
    fn test_join_exact_and_flipped() {
        let truth = vec![het(5, PhasedZygosity::PhasedHet01, Some(5))];
        let query = vec![het(5, PhasedZygosity::PhasedHet10, Some(5))];
        let (vertices, account) = join_inputs(truth, query).unwrap();
        assert_eq!(vertices.len(), 1);
        assert_eq!(vertices[0].query(), Some((Some(5), PhaseMatch::Mismatch)));
        assert_eq!(account.scored(), 1);
        assert_eq!(account.scored_query_phased(), 1);
        assert!(account.identities_hold());
    }

    /// An allele that exists on only one side is unmatched.
    #[test]
    fn test_join_unmatched() {
        let truth = vec![het(5, PhasedZygosity::PhasedHet01, Some(1)), other_het(9, PhasedZygosity::PhasedHet01)];
        let query = vec![het(5, PhasedZygosity::PhasedHet01, Some(1))];
        let (_, account) = join_inputs(truth, query).unwrap();
        assert_eq!(account.truth_unmatched(), 1);
        assert_eq!(account.query_unmatched(), 0);
        assert_eq!(account.scored(), 1);
        assert!(account.identities_hold());
    }

    /// A homozygous match is counted and not scored.
    #[test]
    fn test_join_both_homozygous() {
        let truth = vec![hom(5)];
        let query = vec![hom(5)];
        let (vertices, account) = join_inputs(truth, query).unwrap();
        assert!(vertices.is_empty());
        assert_eq!(account.dropped_both_homozygous(), 1);
        assert_eq!(account.scored(), 0);
        assert!(account.identities_hold());
    }

    /// Heterozygous against homozygous is counted in the direction of the mismatch.
    #[test]
    fn test_join_het_hom_differences() {
        let truth = vec![het(5, PhasedZygosity::PhasedHet01, Some(1)), hom(8)];
        let query = vec![hom(5), het(8, PhasedZygosity::PhasedHet01, Some(1))];
        let (vertices, account) = join_inputs(truth, query).unwrap();
        assert!(vertices.is_empty());
        assert_eq!(account.truth_het_query_hom(), 1);
        assert_eq!(account.truth_hom_query_het(), 1);
        assert!(account.identities_hold());
    }

    /// An unphased truth genotype is dropped even when the query is phased.
    #[test]
    fn test_join_truth_unphased() {
        let truth = vec![het(5, PhasedZygosity::UnphasedHeterozygous, None)];
        let query = vec![het(5, PhasedZygosity::PhasedHet01, Some(1))];
        let (vertices, account) = join_inputs(truth, query).unwrap();
        assert!(vertices.is_empty());
        assert_eq!(account.truth_unphased(), 1);
        assert!(account.identities_hold());
    }

    /// An unphased query genotype is scored and counted separately from phased query genotypes.
    #[test]
    fn test_join_query_unphased() {
        let truth = vec![het(5, PhasedZygosity::PhasedHet01, Some(1))];
        let query = vec![het(5, PhasedZygosity::UnphasedHeterozygous, None)];
        let (vertices, account) = join_inputs(truth, query).unwrap();
        assert_eq!(vertices[0].query(), None);
        assert_eq!(account.scored_query_unphased(), 1);
        assert_eq!(account.scored_query_phased(), 0);
        assert!(account.identities_hold());
    }

    /// A mix of join outcomes satisfies both side identities.
    #[test]
    fn test_join_identities_on_a_mix() {
        let truth = vec![
            het(1, PhasedZygosity::PhasedHet01, Some(1)),
            het(2, PhasedZygosity::PhasedHet01, None),
            het(3, PhasedZygosity::UnphasedHeterozygous, None),
            hom(4),
            hom(5),
            other_het(6, PhasedZygosity::PhasedHet01),
        ];
        let query = vec![
            het(1, PhasedZygosity::PhasedHet10, Some(9)),
            het(2, PhasedZygosity::UnphasedHeterozygous, None),
            het(3, PhasedZygosity::PhasedHet01, Some(1)),
            hom(4),
            het(5, PhasedZygosity::PhasedHet01, Some(1)),
            hom(7),
        ];
        let (_, account) = join_inputs(truth, query).unwrap();
        assert_eq!(account.scored(), 2);
        assert_eq!(account.scored_query_phased(), 1);
        assert_eq!(account.scored_query_unphased(), 1);
        assert_eq!(account.truth_unphased(), 1);
        assert_eq!(account.dropped_both_homozygous(), 1);
        assert_eq!(account.truth_hom_query_het(), 1);
        assert_eq!(account.truth_unmatched(), 1);
        assert_eq!(account.query_unmatched(), 1);
        assert!(account.identities_hold());
    }

    /// A region given out of order is sorted, joined, and scored with the account and pair counts.
    #[test]
    fn test_score_phase_region() {
        let mut region = MultiRegion::new(
            0, crate::data_types::coordinates::Coordinates::new("chr1".to_string(), 0, 20),
            vec![
                vec![
                    het(9, PhasedZygosity::PhasedHet01, Some(1)),
                    het(5, PhasedZygosity::PhasedHet01, Some(1)),
                ],
                vec![
                    het(5, PhasedZygosity::PhasedHet01, Some(1)),
                    het(9, PhasedZygosity::PhasedHet01, Some(1)),
                ],
            ],
        ).unwrap();
        let score = score_phase_region(&mut region, u64::MAX).unwrap();
        assert_eq!(score.account().scored(), 2);
        assert!(score.account().identities_hold());
        assert_eq!(score.switches().switches(), 0);
        assert_eq!(score.switches().flips(), 0);
        assert!(score.switches().events().is_empty());
        assert_eq!(score.metrics(), &SummaryMetrics::new(1, 0, 1, 0));
    }

    /// Adding two scores sums the counts and appends the state changes in order.
    /// The same addition works from a borrowed score and leaves that score's events in place.
    #[test]
    fn test_phase_score_add_assign() {
        let mut total = PhaseScore::new(
            PhaseAccount::default(),
            SummaryMetrics::new(1, 0, 1, 0),
            PhaseSwitches::new(1, 0, vec![SwitchEvent::new("chr1", 0, 11, SwitchType::Switch)]),
        );
        total += PhaseScore::new(
            PhaseAccount::default(),
            SummaryMetrics::new(2, 1, 2, 0),
            PhaseSwitches::new(0, 1, vec![SwitchEvent::new("chr1", 10, 21, SwitchType::SwitchFlip)]),
        );
        assert_eq!(total.switches().switches(), 1);
        assert_eq!(total.switches().flips(), 1);
        assert_eq!(total.switches().switchflips(), 3);
        assert_eq!(total.metrics(), &SummaryMetrics::new(3, 1, 3, 0));
        assert_eq!(total.switches().events().len(), 2);
        assert_eq!(total.switches().events()[1].switch_type(), SwitchType::SwitchFlip);

        let borrowed = PhaseScore::new(
            PhaseAccount::default(),
            SummaryMetrics::new(1, 0, 1, 0),
            PhaseSwitches::new(1, 0, vec![SwitchEvent::new("chr2", 30, 41, SwitchType::Switch)]),
        );
        total += &borrowed;
        assert_eq!(total.switches().switches(), 2);
        assert_eq!(total.switches().flips(), 1);
        assert_eq!(total.metrics(), &SummaryMetrics::new(4, 1, 4, 0));
        assert_eq!(total.switches().events().len(), 3);
        assert_eq!(total.switches().events()[2].chromosome(), "chr2");
        assert_eq!(borrowed.switches().events().len(), 1);
    }

    /// Builds a phased vertex in one truth block and one query block.
    /// # Arguments
    /// * `position` - 0-based position
    /// * `truth_block` - truth phase-set id
    /// * `query_block` - query phase-set id
    /// * `state` - match or mismatch against the truth genotype
    fn phased(position: u64, truth_block: u64, query_block: u64, state: PhaseMatch) -> PhaseVertex {
        PhaseVertex::new(position, Some(truth_block), Some((Some(query_block), state)))
    }

    /// Counts switches on a hand-built vertex list.
    /// # Arguments
    /// * `vertices` - variants already in position order
    fn count_all(vertices: &[PhaseVertex]) -> PhaseSwitches {
        count_switches("chr1", vertices)
    }

    /// One isolated mismatch between two matches is a flip, and both edges are labeled switchflip.
    #[test]
    fn test_one_flip_is_two_switchflip_edges() {
        let switches = count_all(&[
            phased(0, 1, 1, PhaseMatch::Match),
            phased(10, 1, 1, PhaseMatch::Mismatch),
            phased(20, 1, 1, PhaseMatch::Match),
        ]);
        assert_eq!(switches.switches(), 0);
        assert_eq!(switches.flips(), 1);
        assert_eq!(switches.switchflips(), 2);
        assert_eq!(switches.events(), vec![
            SwitchEvent::new("chr1", 0, 11, SwitchType::SwitchFlip),
            SwitchEvent::new("chr1", 10, 21, SwitchType::SwitchFlip),
        ]);
    }

    /// Three consecutive state changes pair into one flip and one leftover switch.
    #[test]
    fn test_three_changes_are_one_flip_and_one_switch() {
        let switches = count_all(&[
            phased(0, 1, 1, PhaseMatch::Match),
            phased(10, 1, 1, PhaseMatch::Mismatch),
            phased(20, 1, 1, PhaseMatch::Match),
            phased(30, 1, 1, PhaseMatch::Mismatch),
        ]);
        assert_eq!(switches.switches(), 1);
        assert_eq!(switches.flips(), 1);
        assert_eq!(switches.switchflips(), 3);
        assert_eq!(
            switches.events().iter().map(SwitchEvent::switch_type).collect::<Vec<_>>(),
            vec![SwitchType::SwitchFlip, SwitchType::SwitchFlip, SwitchType::Switch]
        );
        assert_eq!(switches.events()[2], SwitchEvent::new("chr1", 20, 31, SwitchType::Switch));
    }

    /// A stable edge splits two state changes into two switches.
    #[test]
    fn test_stable_edge_keeps_two_switches() {
        let switches = count_all(&[
            phased(0, 1, 1, PhaseMatch::Match),
            phased(10, 1, 1, PhaseMatch::Mismatch),
            phased(20, 1, 1, PhaseMatch::Mismatch),
            phased(30, 1, 1, PhaseMatch::Match),
        ]);
        assert_eq!(switches.switches(), 2);
        assert_eq!(switches.flips(), 0);
        assert_eq!(switches.switchflips(), 2);
        assert_eq!(switches.events(), vec![
            SwitchEvent::new("chr1", 0, 11, SwitchType::Switch),
            SwitchEvent::new("chr1", 20, 31, SwitchType::Switch),
        ]);
    }

    /// A truth-block or query-block boundary does not connect neighboring sites.
    #[test]
    fn test_block_boundary_is_not_a_switch() {
        let switches = count_all(&[
            phased(0, 1, 1, PhaseMatch::Match),
            phased(10, 1, 2, PhaseMatch::Mismatch),
            phased(20, 2, 1, PhaseMatch::Mismatch),
            PhaseVertex::new(30, Some(1), None),
            phased(40, 1, 1, PhaseMatch::Match),
        ]);
        assert_eq!(switches.switches(), 0);
        assert_eq!(switches.flips(), 0);
        assert!(switches.events().is_empty());
    }

    /// Builds a region with one truth and one query SNV.
    /// # Arguments
    /// * `region_id` - id for the region
    /// * `chrom` - chromosome name
    /// * `start` - 0-based start
    /// * `end` - 0-based exclusive end
    /// * `position` - position of both variants
    fn small_region(region_id: u64, chrom: &str, start: u64, end: u64, position: u64) -> MultiRegion {
        MultiRegion::new(
            region_id, crate::data_types::coordinates::Coordinates::new(chrom.to_string(), start, end),
            vec![
                vec![het(position, PhasedZygosity::PhasedHet01, Some(1))],
                vec![het(position, PhasedZygosity::PhasedHet01, Some(1))],
            ]
        ).unwrap()
    }

    /// The regions of one chromosome combine and other chromosomes stay separate.
    #[test]
    fn test_collapse_regions_by_chromosome() {
        let regions = vec![
            small_region(0, "chr1", 0, 10, 5),
            small_region(1, "chr1", 20, 30, 25),
            small_region(2, "chr2", 0, 10, 5),
        ];
        let collapsed = collapse_regions_by_chromosome(regions).unwrap();
        assert_eq!(collapsed.len(), 2);
        assert_eq!(collapsed[0].region_id(), 0);
        assert_eq!(collapsed[0].coordinates().chrom(), "chr1");
        assert_eq!((collapsed[0].coordinates().start(), collapsed[0].coordinates().end()), (0, 30));
        assert_eq!(collapsed[0].variants()[0].len(), 2);
        assert_eq!(collapsed[0].variants()[1].len(), 2);
        assert_eq!(collapsed[1].coordinates().chrom(), "chr2");
        assert_eq!(collapsed[1].variants()[0].len(), 1);
    }

}
