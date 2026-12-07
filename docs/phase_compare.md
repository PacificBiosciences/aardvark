# Phase compare guide
The `aardvark phase-compare` command is used to compare the haplotype phasing of a "query" call set against a "truth" call set.
The `phase-compare` command will load the query and truth variant sets, match the heterozygous variants between them, and then compare the phase relationship of each pair of matched variants inside a distance window.
The main output is a summary statistic file reporting precision, recall, and F1 score measuring how well the "query" phasing agrees with the "truth" phasing.

Table of contents:

* [Quickstart](#quickstart)
* [Output files](#output-files)
  * [Summary statistics file](#summary-statistics-file)
  * [Block statistics file](#block-statistics-file)
  * [Debug folder](#debug-folder)
* [Method references](#method-references)
* [Method limitations](#method-limitations)
  * [Known divergences from PIE](#known-divergences-from-pie)
  * [Known divergences from WhatsHap compare](#known-divergences-from-whatshap-compare)

# Quickstart
The following command compares the phasing of a query call set against a truth call set inside the confidence regions.

```bash
aardvark phase-compare \
    --truth-vcf <VCF> \
    --query-vcf <VCF> \
    --regions <BED> \
    --output-dir <DIR>
```

Required parameters:
* `--truth-vcf <VCF>` - Input truth variant call set, which must be tabix-indexed. Phase blocks are read from the `PS` tag, and phased variants without a `PS` value share one block.
* `--query-vcf <VCF>` - Input query variant call set, which must be tabix-indexed. Phase blocks are read the same way as the truth.
* `--regions <BED>` - Input regions to perform the switch error analysis. Any variants from either truth or query that are not **fully-contained** within these regions will be excluded. By default, a pair of variants is only compared when both are in the same region.
* `--output-dir <DIR>` - Primary output folder containing the [summary statistics file](#summary-statistics-file) and the [block statistics file](#block-statistics-file)

## Additional options
* `--threads <THREADS>` - The number of compute threads to use for the comparison step
* `--output-debug <DIR>` - Creates a [debug folder](#debug-folder)
* `--max-window-length <BP>` - The maximum distance between two variants for their pair to be compared. Default `2500000` (2.5 Mbp).
* `--truth-sample <SAMPLE>` and `--query-sample <SAMPLE>` - Allows for the specification of the truth or query sample name in the provided VCF. This is usually only needed when they are multi-sample VCFs.

# Output files
## Summary statistics file
The summary statistics file (`phase_summary.tsv`) is a TSV output containing high-level summary metrics for the phasing comparison, including pair counts and switch counts.
The file starts with `##key=value` header rows for `aardvark_version`, `datetime`, and `command`, followed by the column names and data rows.
There is one data row for each chromosome with compared variants, in BED order, followed by an `ALL` row with the totals.

### Fields
* `compare_label` - A user-provided comparison label that is just passed through to this output. Specified via `--compare-label` option.
* `region_label` - The chromosome for the row, or `ALL` for the totals across all chromosomes.
* `metric_f1` - The F1 score metric, which is calculated as the harmonic mean of recall and precision. It is often used as an overall summary metric for comparisons.
* `metric_recall` - The recall metric, which is calculated as `truth_tp / truth_total`.
* `metric_precision` - The precision metric, which is calculated as `query_tp / (query_tp + query_fp)`.
* `switchflips` - Every state change, `switches + 2 * flips`.
* `switches` - State changes between neighboring phased variants that share a truth phase block and a query phase block, after flips have been paired off from the left of each run.
* `flips` - Pairs of state changes that enclose a single variant. A run of three changes is one flip and one switch.
* `truth_total` - The total number of variant pairs that the truth phases together.
* `truth_tp` - The number of truth pairs where the query has the same phase relationship, indicating a true positive (TP). Flipping an entire query phase block does not change this value.
* `truth_fn` - The number of truth pairs where the query leaves a variant unphased or places the two variants in different phase blocks, indicating a false negative (FN).
* `query_total` - The total number of variant pairs that both the truth and the query phase together.
* `query_tp` - The number of query pairs with the same phase relationship as the truth, indicating TP. This value is always equal to `truth_tp`.
* `query_fp` - The number of query pairs with a different phase relationship than the truth, indicating a false positive (FP).

### Example
This snippet of the summary file shows the first three chromosomes and the `ALL` row.

```
compare_label	region_label	metric_f1	metric_recall	metric_precision	switchflips	switches	flips	truth_total	truth_tp	truth_fn	query_total	query_tp	query_fp
phase-compare	chr1	0.8344703787426506	0.7204626348939875	0.9913428627373077	124	66	29	77243806	55651276	21592530	56137264	55651276	485988
phase-compare	chr2	0.8806365143811566	0.7928599771161796	0.9902678281413975	137	85	26	74116121	58763706	15352415	59341225	58763706	577519
phase-compare	chr3	0.8679109222657418	0.7696774930266198	0.994887793112329	100	52	24	80575343	62017028	18558315	62335701	62017028	318673
...
phase-compare	ALL	0.8686129007247891	0.77428099761825	0.9891188454339332	1684	882	401	1057768019	819009677	238758342	828019485	819009677	9009808
```

## Block statistics file
The block statistics file (`phase_stats.tsv`) contains statistics primarily describing the query call set.
The file starts with the same `##key=value` header rows as the summary.
There is one data row for each query chromosome that has variants, in query header order, followed by an `ALL` row.
In contrast to the error analysis, variants are not filtered according to `--regions` when loading phase blocks.

### Fields
* `compare_label` - A user-provided comparison label that is just passed through to this output. Specified via `--compare-label` option.
* `region_label` - The chromosome for the row, or `ALL` for the totals across all chromosomes.
* `het_phased` - The number of phased heterozygous entries.
* `het_unphased` - The number of unphased heterozygous entries.
* `hom` - The number of homozygous-alternate entries.
* `blocks` - The number of phase blocks, including singletons. Phased heterozygous entries with the same `PS` tag form one block, and entries with no `PS` tag share one block on that chromosome. A block length is `last - first + 1`.
* `singleton_blocks` - The number of blocks that contain exactly one phased heterozygous entry.
* `ng50` - NG50 of the block lengths. A chromosome row uses that contig's length from the query VCF header. The `ALL` row uses the sum of every contig length in the header.
* `mean_block_length` - Mean block length in bases, rounded to the nearest base.
* `ngc50` - "Corrected NG50", which is the NG50 of the block lengths after each block is split at switch events from the scored regions. A block with no scored switch inside it stays one piece. While NG50 is computed using the full blocks, switch flip errors are only identified in the `--regions`.
* `mean_correct_block_length` - Mean length of those split pieces, rounded to the nearest base.

### Example
This snippet shows two chromosomes and the `ALL` row.
`chr1` has one block of length 21 on a contig of length 40, and one switch splits that block into two pieces of length 1.
`chr2` has one block of length 15 on a contig of length 20 and no switches.
The header also contains a decoy contig of length 40, so the `ALL` genome is 100 and neither NG50 nor NGC50 reaches half of it.

```
compare_label	region_label	het_phased	het_unphased	hom	blocks	singleton_blocks	ng50	mean_block_length	ngc50	mean_correct_block_length
phase-compare	chr1	2	1	1	1	0	21	21	0	1
phase-compare	chr2	2	0	0	1	0	15	15	15	15
phase-compare	ALL	4	1	1	2	0	0	18	0	6
```

## Debug folder
The debug folder (`--output-debug`) contains files that may be useful for debugging errors from aardvark.
The following files are currently created when this option is specified:

* `cli_settings.json` - JSON dump of the exact parameters that were used to run Aardvark
* `phase_summary_extended.tsv` - An [extended summary file](#extended-summary-file) with the same rows as `phase_summary.tsv` plus extra variant-accounting columns.
* `switches.tsv` - One row per state change. The file starts with the same `##key=value` header rows as the summary. `start` is the 0-based position of the first variant and `end` is the 0-based position of the second variant plus one. `switch_type` is `switchflip` when the change is one edge of a flip, and `switch` otherwise.

### Extended summary file
This file has the same rows as [`phase_summary.tsv`](#summary-statistics-file), plus the variant-accounting columns below.
It starts with the same `##key=value` header rows.

Additional Fields:
* `truth_loaded` - The number of truth variants loaded from the regions.
* `query_loaded` - The number of query variants loaded from the regions.
* `truth_unmatched` - The number of truth variants without an exact allele match in the query.
* `query_unmatched` - The number of query variants without an exact allele match in the truth.
* `dropped_both_homozygous` - The number of matched variants that are homozygous in both the truth and query.
* `truth_het_query_hom` - The number of matched variants that are heterozygous in the truth and homozygous in the query.
* `truth_hom_query_het` - The number of matched variants that are homozygous in the truth and heterozygous in the query.
* `truth_unphased` - The number of matched heterozygous variants that the truth does not phase.
* `scored` - The number of matched heterozygous variants that the truth phases. These are the variants used to build pairs.
* `scored_query_phased` - The number of `scored` variants that the query also phases.
* `scored_query_unphased` - The number of `scored` variants that the query does not phase. Every pair with one of these variants is a false negative.

# Method references
Aardvark's phase comparison metrics are based on the Phasing F1 described in [Rethinking long-read haplotype phasing evaluation with Phasing F1-score](https://academic.oup.com/bib/article/27/6/bbag634/9085567) and computed by the [PIE](https://github.com/JMencius/pie) toolkit, as well as metrics reported by WhatsHap compare in [Read-Based Phasing and Analysis of Phased Variants with WhatsHap](https://doi.org/10.1007/978-1-0716-2819-5_8).
In addition to citing Aardvark, we recommend citing one or both of these papers when using the corresponding metrics.

# Method limitations
Variants that enter the pair score are limited as follows:
* Exact match - A truth variant and a query variant are paired only when the position and both allele sequences are identical. Shared prefix and suffix bases are trimmed before this comparison unless `--disable-variant-trimming` is set. A different representation of the same allele stays unmatched and is counted in `truth_unmatched` or `query_unmatched`.
* Confidence regions - A variant must be fully inside a confidence interval.
* Zygosity and phase - A paired variant must be heterozygous, and the truth genotype must be phased. Homozygous variants and heterozygous variants the truth leaves unphased are counted in `phase_summary_extended.tsv` and left out of the pairs.
* Distance - A pair is compared only when the two variants are at most `--max-window-length` apart.

## Known divergences from PIE
Aardvark will generate results that are highly similar to PIE, but with some intentional differences to better match standards within the tool:

* Algorithm - PIE uses a true pair-wise comparison between variants, O(N^2). Aardvark instead leverages known relationships between tracked counts to perform a single linear pass over the data, O(N).
* Multi-ALT records - PIE keeps one vertex for a record with more than one ALT. Aardvark splits the genotype into one entry per ALT (`1|2` becomes `1|0` and `0|1`), which adds a pair between those two alleles. Separate records at the same position stay separate sites in both tools.
* Genotype mismatches - PIE drops a site whose genotype alleles differ. Aardvark matches each ALT entry on its own.
* Interval membership - PIE keeps a variant when its start position falls inside a BED interval. Aardvark keeps a variant only when the variant is fully inside the interval.
* Chromosomes - PIE's default `--chrom` is chr1 through chr22. chrX and chrY are scored when they are named in `--chrom`. Aardvark scores every chromosome present in the BED.
* Spanning and symbolic alleles - Aardvark drops an ALT of `*` and a symbolic allele such as `<INV>`. PIE keeps the record when the genotype is heterozygous.
* Soft tail weight - PIE gives a pair past `max_len` a weight of `1 / (distance - max_len)`. Aardvark leaves those pairs out of the counts.

## Known divergences from WhatsHap compare
WhatsHap [`compare`](https://whatshap.readthedocs.io/en/stable/guide.html#whatshap-compare-comparing-variant-files) reports every state change as `all_switches`, the same count as `switchflips`, and reports the switch/flip split in `all_switchflips`.
The counts agree when both tools see the same sites, and they diverge for these reasons:

* Benchmark regions - WhatsHap scores every shared heterozygous site on a chromosome. Aardvark scores a variant only when it lies fully inside a BED interval. `--span-bed-gaps` lets an edge cross the gaps between intervals on a chromosome, and variants outside the intervals stay unloaded.
* Duplicate positions - WhatsHap keeps the first record at a position and skips later records there. Aardvark keeps every record.
* Same-position edges - Two records at one position form an edge when their phase states differ. WhatsHap never loads the second record, so that edge is absent from its count.
* Multi-ALT records - WhatsHap skips a record whose ALT field lists more than one allele. Aardvark scores each ALT as its own site.
