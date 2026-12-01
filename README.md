# delscan

**Coverage-based deletion discovery and genotyping from short-read BAMs.**

delscan finds regions of a reference genome that are missing from a sample, and then genotypes every
sample at every region. It was written for ancient and other low-coverage bacterial genomes, where
reads are short, sparse and mostly single-end. In that setting structural-variant callers have no
signal to work with, and a depth cutoff calls a "deletion" wherever coverage is merely low.

delscan asks a different question of every gap in coverage: *how likely is a gap this long, given how
densely this sample's reads fall right next to it?*

![How delscan works: a depth threshold with merging turns depleted regions into one large false deletion call. delscan scan tests each gap against the sample's own read density, delscan merge combines gaps from all samples into shared regions, delscan genotype gives every sample one of four genotypes at every region, and delscan events and delscan tree place the losses on a phylogeny](docs/figures/overview.svg)

## Contents

- [Install](#install)
- [What you need](#what-you-need)
- [Quick start](#quick-start)
- [How it works](#how-it-works)
- [Commands](#commands)
- [Output files](#output-files)
- [Genotypes](#genotypes)
- [The exclusion mask](#the-exclusion-mask)
- [Contaminated BAMs: robust dispersion](#contaminated-bams-robust-dispersion)
- [Region ids (`DS####`)](#region-ids-ds)
- [Mapping losses onto a phylogeny](#mapping-losses-onto-a-phylogeny)
- [Reading the results](#reading-the-results)
- [Troubleshooting](#troubleshooting)

## Install

delscan is installed into a conda/mamba environment, and every run uses that installation.

```bash
git clone https://github.com/Kelzor/delscan.git && cd delscan
mamba env create -f environment.yml      # python 3.12, pysam, numpy (+ pip)
mamba activate delscan
bash scripts/install.sh                  # installs this checkout as a snapshot and records its commit
delscan --version                        # prints the version and the commit it was installed from
```

To update, run `git pull` and then `bash scripts/install.sh` again. `install.sh` refuses to install a
working tree with uncommitted changes, so an installation can always be traced back to a commit.

For development, use `pip install -e .` instead and run the tests with
`python -m unittest discover -s tests`.

Requirements: Python 3.9 or later, `numpy` and `pysam`. The tree subcommands use only the standard library.

## Inputs

**For every sample, a BAM that is:**

- coordinate-sorted and indexed (`.bai` next to the `.bam`);
- made of **single-end or merged (collapsed) reads**, so that each read is one whole DNA fragment;
- **duplicate-marked**, because delscan skips reads flagged as duplicates but counts every copy of an
  unmarked one;
- aligned with a mapper that reports a meaningful mapping quality (MAPQ). Reads below `--mapq`
  (default 30) are ignored.

**The same reference for every sample.** Regions are genotyped by coordinate, so all BAMs in one
analysis must share one reference and one set of contig names.

delscan does not need `bwa aln`. That is what it was developed and validated on, and `bwa aln` is a
good fit because it aligns end to end without soft clipping. Other aligners work as long as the BAM has
real alignment coordinates. Soft-clipped bases are ignored, and only the aligned span of a read counts.

**Paired-end data.** delscan does not use pairing information: every alignment is treated as its own
fragment. In an unmerged paired-end BAM the unsequenced insert between two mates would therefore look
like a stretch of missing coverage. That case has not been validated, so merge overlapping pairs first
(for example with fastp or AdapterRemoval) and map the merged reads, or restrict the BAM to them.

**Optional extras that make results much easier to interpret:**

| File | Option | What it is for |
|---|---|---|
| BED of repeat and unmappable sequence | `--mask` | keeps repeats and multi-copy families out of the rate estimates; see [the exclusion mask](#the-exclusion-mask) |
| GFF3 annotation | `--gff` | lists the genes that each gap overlaps, with the fraction of each gene inside the gap |
| BED of named regions | `--known` | labels gaps that coincide with regions you already know (for example regions of difference in the *M. tuberculosis** complex) |
| Two-column TSV, `sample<TAB>group` | `collate --groups` | counts deletions per group of samples |

Sample names come from the BAM file name with a trailing `.bam` and common mapping suffixes removed.
If your files are named differently, pass `--sample-regex`, a regular expression whose first group is
the sample name.

## Quick start

On a workstation, with the environment active:

```bash
# 1. Find candidate gaps in each BAM
for b in bams/*.bam; do
  delscan scan "$b" -o out/$(basename "$b" .bam) --mask mask.bed --gff genes.gff --cache cache
done

# 2. Combine the candidates from all samples into one set of regions
delscan merge out/*.calls.tsv -o regions.bed

# 3. Genotype every sample at every region
delscan genotype regions.bed bams/*.bam -o genotypes.tsv --mask mask.bed --cache cache

# 4. A region-by-sample matrix, with counts per group
delscan collate genotypes.tsv -o matrix.tsv --groups groups.tsv --order order.txt
```

On a Slurm cluster, `scripts/run_delscan.sh` chains the same four steps as dependent jobs. It takes a
list of BAMs, an output directory and a directory holding `mask_merged.bed`, `genes.gff`,
`known_RD.bed`, `groups.tsv` and `order.txt`:

```bash
SBATCH_EXTRA='-p mypartition -q myqos' bash scripts/run_delscan.sh bams.list outdir targets/
```

Expect about a minute per BAM per step at 140x.

The `--cache` directory holds one `.npz` file per BAM with its read coordinates, so later runs over
other region sets are nearly instant. A cache is valid only for the MAPQ it was built with.

## How it works

The figure at the top shows the idea. In detail, for every zero-coverage gap:

1. **Read start rate.** delscan takes the rate of read starts per bp (lambda) from up to 2 kb of
   unmasked flank on each side of the gap. On the upstream side, the stretch of about one read length next to the gap is
   skipped, because a read starting there would reach into the gap, so a real deletion depletes starts there.
2. **Expected reads.** The number of reads that would overlap the gap if its sequence were present is
   mu = lambda x (L + mean read length - 1), where L is the gap length.
3. **Test.** The observed read count is tested against a negative binomial distribution with mean mu.
   Its dispersion k is fitted per sample from genome-wide 500 bp windows, each predicted from its own
   flanks, so the sample's real unevenness (GC bias, capture, damage) sets the null instead of an
   assumption of Poisson. Windows that are masked, touch a zero-coverage run, or have poorly covered
   flanks are dropped, so the number of windows varies by genome. It is recorded as
   `dispersion_windows` in each sample's `.stats.tsv`.
4. **E-value.** E = p x the number of reads in unmasked sequence, which is the number of gaps this
   extreme expected anywhere in the genome by chance.
5. **Breakpoint uncertainty.** Without soft clips the breakpoints are bounded by coverage, not
   resolved. `bp_unc` = 1/lambda is how far outside the true breakpoint the gap edges sit on average:
   about 0.7 bp at 140x and about 17 bp at 3x.
6. **Edge shape.** `ramp_L` and `ramp_R` give the distance in bp from each gap edge to where depth
   recovers to half the flank plateau. A clean deletion recovers within about one read length.
   Divergent or repetitive sequence tapers slowly and is flagged `GRADUAL_EDGE`.

Gaps separated by short islands holding at most two reads are merged before testing, and the island's
reads count against the gap.

**What depth does to the answer.** At 0.5x a 300 bp gap is routine. At 100x it is impossible by chance.
In between, the answer depends on how uneven that sample's coverage is, which is exactly what the
fitted dispersion k measures. A single depth threshold cannot make that distinction.

### Why not an existing tool

- **SV callers** (delly, manta, lumpy, GRIDSS) call deletions from discordant pairs and
  split or soft-clipped reads. `bwa aln` aligns end to end and never soft-clips, and ancient reads are
  mostly collapsed singletons, so these callers have no signal.
- **Depth thresholds** (mosdepth with bedtools, CNVnator) call a deletion wherever depth falls below a
  fraction of the mean. They cannot tell a gap that is expected by chance in a sparse sample from one
  that is impossible by chance in a deep one.

## Commands

Every command takes `--help`.

| Command | Input | Output |
|---|---|---|
| `delscan scan` | one BAM | candidate gaps with statistics (`.calls.tsv`) and per-sample numbers (`.stats.tsv`) |
| `delscan merge` | `.calls.tsv` files from many samples | consensus regions as a BED |
| `delscan genotype` | a BED and one or more BAMs | one genotype per sample per region |
| `delscan collate` | genotype tables | a region-by-sample matrix with counts per group |
| `delscan events` | a rooted tree and genotype tables | loss events per locus, by irreversible parsimony |
| `delscan tree` | an events table | a self-contained interactive HTML page |
| `delscan check` | that HTML page | a validation, without needing a browser |

### Options shared by `scan` and `genotype`

| Option | Default | Meaning |
|---|---|---|
| `--mapq` | 30 | minimum mapping quality |
| `--mask` | none | BED of repeat or unmappable sequence; see [the exclusion mask](#the-exclusion-mask) |
| `--flank` | 2000 | bp of flank on each side used for the local read rate |
| `--cache` | none | directory for per-BAM read caches, reused by later steps |
| `--sample-regex` | none | regex whose first group is the sample name |
| `--k-method` | `moments` | `robust` for BAMs with pile-ups of other species' reads; see [below](#contaminated-bams-robust-dispersion) |

### Options specific to `scan`

| Option | Default | Meaning |
|---|---|---|
| `--gff`, `--known` | none | annotation files for the `genes` and `known` columns |
| `--max-depth` | 0 | depth counted as "no coverage" |
| `--seed-len` | 20 | shortest zero-coverage run used as a seed |
| `--island-bp`, `--island-reads` | 500, 2 | merge seeds across islands this long holding at most this many reads |
| `--min-len` | 100 | shortest gap reported |
| `--evalue` | 0.01 | E-value needed for `PASS` |
| `--report-evalue` | 10 | gaps above this E-value are not reported |
| `--min-flank` | 0.2 | flank depth, as a fraction of the sample median, needed for `PASS` |
| `--ramp-mult` | 3 | an edge ramp longer than this many read lengths is `GRADUAL_EDGE` |
| `--max-masked` | 0.5 | masked fraction above which the `MASKED` caution is added |

### Options specific to `merge`, `genotype` and `collate`

| Command | Option | Default | Meaning |
|---|---|---|---|
| `merge` | `--reciprocal` | 0.5 | reciprocal overlap needed to put two calls in one cluster |
| `merge` | `--all-filters` | off | use every call, not only `PASS` |
| `genotype` | `--alpha` | 1e-3 | probability of seeing this few reads if present, below which absence is called |
| `genotype` | `--present-ratio` | 0.5 | observed over expected reads at or above which a region is `PRESENT` |
| `genotype` | `--del-breadth` | 0.2 | largest breadth for `DEL` rather than `PARTIAL` |
| `collate` | `--groups`, `--order` | none | group assignments, and the order of sample columns |

## Output files

### `scan`: `<prefix>.calls.tsv`

One row per candidate gap.

| Column | Meaning |
|---|---|
| `sample`, `contig`, `start`, `end`, `length` | the gap |
| `obs_reads`, `exp_reads` | reads overlapping the gap, and the number expected if it were present |
| `log10p`, `evalue` | the significance of the depletion |
| `bp_unc` | breakpoint uncertainty in bp (1/lambda) |
| `breadth` | fraction of the gap that has any coverage |
| `flank_depth_L`, `flank_depth_R`, `flank_breadth` | the flanks the rate was taken from |
| `lambda_src` | where lambda came from (the flanks, or the genome-wide rate if a flank was itself a gap) |
| `ramp_L`, `ramp_R` | distance to where depth recovers; see above |
| `masked_frac` | fraction of the gap inside the exclusion mask |
| `filter` | `PASS`, or one or more of `NOT_SIGNIF`, `LOW_FLANK` (flank below 0.2x the median), `GRADUAL_EDGE` |
| `caution` | notes that never fail a call: `MASKED` (more than half the gap is masked), `EDGE_UNTESTED` (the flank is masked), `FLANK_GAP` (the flank is itself a gap, so the global rate was used) |
| `known`, `genes` | overlapping named regions (`--known`) and GFF features (`--gff`) |

### `scan`: `<prefix>.stats.tsv`

One row per sample: `n_reads`, `mean_aligned_len`, `start_rate`, `mean_depth`, `median_depth`,
`breadth_unmasked`, `nb_size_k` (the dispersion), `dispersion_windows`, `unmasked_bp`, the MAPQ and the
delscan version, plus `n_candidates` and `n_pass`. Check `nb_size_k` first when a sample looks odd.

### `merge`: regions BED

`#contig start end region_id n_samples samples start_range end_range rep_sample`. Region ids are
described [below](#region-ids-ds).

### `genotype`: genotype table

`sample`, `region_id`, `contig`, `start`, `end`, `length`, `genotype`, `obs_reads`, `exp_reads`,
`ratio` (observed over expected), `log10p_present`, `breadth`, `flank_breadth`, `lambda_src`,
`masked_frac`, `sample_mean_depth`.

### `collate`: matrix

One row per region, then a `<group>_DEL/called` count for each group, then one column per sample using
`D` (DEL), `.` (PRESENT), `p` (PARTIAL), `?` (NOPOWER). "Called" counts only samples that are `DEL` or
`PRESENT`, so samples without power do not dilute a group's count.

## Genotypes

At any interval each sample is called one of four things:

| Genotype | Rule |
|---|---|
| **DEL** | significantly fewer reads than expected (p < 1e-3) and breadth at most 0.2 |
| **PARTIAL** | significantly depleted, but breadth above 0.2 |
| **PRESENT** | observed over expected reads of at least 0.5 |
| **NOPOWER** | too little coverage to tell |

NOPOWER is the category that depth thresholds never had. A very low-coverage sample comes out NOPOWER
everywhere, instead of "deleted everywhere".

## The exclusion mask

`--mask` takes a BED of repeat and unmappable sequence, for example PE/PPE/PGRS genes, insertion
sequences, prophages, tRNAs and rRNAs. It is **not** applied to the BAM: no reads are removed, and
masked intervals are still tested. It is a per-base array that

- removes masked bases from the read start rate;
- restricts the global rate, depth and breadth to unmasked bases;
- drops every 500 bp window that touches a masked base from the dispersion fit;
- is reported as `masked_frac` for each interval. Above `--max-masked` (default 0.5) the `MASKED`
  caution is added.

Inside masked sequence, zero coverage cannot separate a deletion from divergence too great to map, so
calls with a high `masked_frac` deserve extra scepticism. Without a mask, repeats inflate the
dispersion and weaken the test.

## Contaminated BAMs: robust dispersion

The default dispersion estimator is a method of moments over window deviations. Because it squares each
deviation, a few windows carrying a pile-up of reads from other species can dominate it and collapse k.
Such pile-ups typically sit on highly conserved genes. A collapsed k removes the power to call real deletions, 
and it shows up as NOPOWER where a BAM that has been competitively mapped gives DEL.

`--k-method robust` (on `scan` and `genotype`) clips such windows when fitting k, using iterative
one-sided sigma clipping that only removes windows far *above* their prediction. It also uses a
clipped-mean flank rate over 250 bp blocks, so a pile-up does not inflate its neighbours' expected
counts. The default (`moments`) is unchanged.

Two caveats. The clipped mean is biased low in very uneven flanks, which makes DEL calls more
conservative there. And it helps only where the problem is pile-ups, so check `nb_size_k` in the
`.stats.tsv` before trusting NOPOWER on a BAM that likely includes reads recruited from other species.

## Region ids (`DS####`)

`merge` numbers its clusters 1..N in genome order and prints them as `DS%04d`. The id is only a
counter for one merge run. **Every merge run restarts at `DS0001`**, so ids from different runs
collide, and adding or removing a sample can renumber a run. Never join tables on the `DS` part alone.
Join on coordinates, or give regions from separate runs a unique prefix first. The tree subcommands
key on the id exactly as written.

## Mapping losses onto a phylogeny

Three subcommands (standard-library code in `src/delscan/tree/`) place each locus's losses on the
branches of a user-supplied rooted tree by irreversible parsimony, and render an interactive page:

```bash
delscan events tree.newick OUTGROUP genotype_dir events.tsv
delscan tree   tree.newick OUTGROUP events.tsv page.html --gff genes.gff --lineages lineages.tsv
delscan check  page.html [expect.tsv]
```

See [docs/tree.md](docs/tree.md).


## Troubleshooting

**`delscan --version` prints no commit.** The tool was installed some way other than
`scripts/install.sh`. Reinstall with the script from a clean checkout.

**`install.sh` refuses to run.** The working tree has uncommitted changes. Commit or stash them, or use
`pip install -e .` for development.

**Installation fails with "Directory not empty" on a shared or network file system.** `install.sh`
already builds in a temporary copy to avoid this. If you build by hand, build outside the network
mount.

**A sample is NOPOWER almost everywhere.** Its coverage is too low or too uneven for the test. Check
`mean_depth` and `nb_size_k` in its `.stats.tsv`. If `nb_size_k` is very small and the BAM was not
taxonomically filtered, try `--k-method robust`.

**Many more calls than expected, or a deletion at every repeat.** Supply a `--mask` for repeats and
multi-copy families. If the BAM was filtered by MAPQ, multi-copy sequence will read as missing.

**Joining tables from different runs gives nonsense.** The `DS####` ids collide between runs; see
[Region ids](#region-ids-ds).

**`ModuleNotFoundError: numpy` or `pysam`.** The environment is not active, or the package was
installed into a different Python. Activate the environment and rerun `bash scripts/install.sh`.
