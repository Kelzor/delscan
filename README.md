# delscan: coverage-based deletion discovery and genotyping from BAMs

`delscan` finds deleted regions in short-read data mapped with `bwa aln`, and genotypes every
sample at every region. It was written for ancient and other low-coverage bacterial genomes
(low depth, collapsed or single-end reads, no soft clips), where structural-variant callers have
nothing to work with and depth thresholds call "deletions" wherever coverage is merely low.

## Install

delscan is installed into a conda/mamba environment; every run uses that installation.

```bash
git clone https://github.com/Kelzor/delscan.git && cd delscan
mamba env create -f environment.yml      # python 3.12, pysam, numpy (+ pip)
mamba activate delscan
bash scripts/install.sh                  # installs this checkout as a snapshot and records its commit
delscan --version                        # prints the version and the commit it was installed from
```

Update by `git pull` followed by `bash scripts/install.sh`. `install.sh` refuses to install a
working tree with uncommitted changes, so an installation can always be traced to a commit. For
development use `pip install -e .` instead. Run the tests with `python -m unittest discover -s tests`.

## Why not an existing tool

- **SV callers** (delly, manta, lumpy, GRIDSS) call deletions from discordant pairs and
  split/soft-clipped reads. `bwa aln` aligns end to end and never soft-clips, and ancient reads
  are mostly collapsed singletons, so these callers have no signal.
- **Depth thresholds** (mosdepth + bedtools, CNVnator) call a deletion wherever depth drops below
  a fraction of the mean. That cannot tell a 300 bp gap at 3x (expected by chance) from one at
  140x (impossible by chance).

## What it does

For every zero-coverage gap it asks how unlikely a gap this long is, given this sample's read
density right next to it.

- The read start rate lambda is taken from 2 kb of unmasked flank on each side. The read-length
  zone next to the gap is skipped, because a real deletion depletes read starts there.
- Expected reads overlapping the gap: mu = lambda x (L + mean read length - 1).
- Observed reads are tested against a negative binomial whose dispersion k is fitted per sample
  from genome-wide 500 bp windows, each predicted from its own flanks, so the sample's real
  capture/GC unevenness sets the null. Windows that are masked, touch a zero-coverage run or have
  poorly covered flanks are dropped, so the number of windows varies by genome; it is recorded as
  `dispersion_windows` in each sample's `.stats.tsv` from `scan`.
- E-value = p x number of reads in unmasked sequence.
- Breakpoint uncertainty is reported as `bp_unc` = 1/lambda (about 0.7 bp at 140x, about 17 bp at 3x).
- Edges: `ramp_L/R` is the distance in bp from the gap edge to where depth recovers to half the
  flank plateau. A clean deletion recovers within about one read length; divergent or repetitive
  sequence tapers slowly and gets `GRADUAL_EDGE`.

Gaps separated by short islands holding at most 2 reads are merged before testing; the island
reads count against the gap in the test.

### Output flags

- `filter`: `PASS`, or one or more of `NOT_SIGNIF`, `LOW_FLANK` (flank < 0.2x median), `GRADUAL_EDGE`.
- `caution` (never fails a call): `MASKED` (more than half the gap is in the exclusion mask),
  `EDGE_UNTESTED` (the flank is masked), `FLANK_GAP` (the flank is itself a gap, so the global rate was used).
- `known`: overlapping named regions from a BED you supply (`--known`).
- `genes`: overlapping GFF features with the fraction of each inside the gap (`--gff`).

### Genotyping

At any interval each sample is called **DEL** (p < 1e-3 and breadth <= 0.2), **PARTIAL**
(significantly depleted but breadth > 0.2), **PRESENT** (observed/expected >= 0.5) or
**NOPOWER** (too little coverage to tell). NOPOWER is the category depth thresholds never had: a
very low-coverage sample comes out NOPOWER everywhere instead of "deleted everywhere".

### The exclusion mask

`--mask` takes a BED of repeat / unmappable sequence (for example PE/PPE/PGRS, insertion
sequences, prophages). It is **not** applied to the BAM: no reads are removed and masked
intervals are still tested. It is a per-base array that removes masked bases from the read-start
rate, restricts the global rate, depth and breadth to unmasked bases, drops any 500 bp window that
touches a masked base from the dispersion fit, and is reported as `masked_frac` per interval
(more than `--max-masked`, default 0.5, adds the `MASKED` caution).

### Robust dispersion for contaminated BAMs (`--k-method robust`)

The default dispersion estimator is a method of moments over window deviations. It squares each
deviation, so a few windows carrying a pile-up of reads from other species (typically on highly
conserved genes, in BAMs that were not filtered taxonomically) can dominate it and collapse k.
That removes the power to call real deletions and shows up as NOPOWER where a clean BAM gives DEL.
`--k-method robust` (on `scan` and `genotype`) clips such windows when fitting k (iterative
one-sided sigma clipping, only windows far *above* their prediction) and uses a clipped-mean flank
rate over 250 bp blocks, so a pile-up does not inflate its neighbours' expected counts. The
default (`moments`) is unchanged. Two caveats: the clipped mean is biased low in very uneven
flanks, which makes DEL calls more conservative there, and it only helps where the problem is
pile-ups, so check `k` before trusting NOPOWER on a contaminated BAM.

## Running

```bash
# whole pipeline as chained Slurm jobs: scan -> merge -> genotype -> collate
bash scripts/run_delscan.sh bams.list outdir targets/   # targets/: mask_merged.bed, genes.gff, known_RD.bed, groups.tsv, order.txt

# or piecemeal
delscan scan  X.bam -o out/X --mask mask.bed --gff genes.gff --known known.bed --cache cache
delscan merge out/*.calls.tsv -o regions.bed
delscan genotype regions.bed *.bam -o gt.tsv --mask mask.bed --cache cache
delscan collate gt.tsv -o matrix.tsv --groups groups.tsv --order order.txt
```

The `--cache` `.npz` stores each BAM's read coordinates, so later genotyping passes over other
region sets are nearly instant. A cache is valid only for the MAPQ it was built with.

## What a `DS####` region id is

`merge` numbers its clusters 1..N in genome order and prints them as `DS%04d`. The id is only a
counter for one merge run: **every merge run restarts at `DS0001`**, so ids from different merge
runs collide, and adding or removing a sample can renumber a run. Never join tables on the `DS`
part alone; use coordinates, or give regions from separate runs a unique prefix first (the `tree/`
tools key on the id exactly as written).

## Mapping losses onto a phylogeny

Three subcommands (stdlib-only code in `src/delscan/tree/`) place each locus's losses on the branches
of a rooted tree with irreversible parsimony and render an interactive page:

```bash
delscan events tree.newick OUTGROUP genotype_dir events.tsv
delscan tree   tree.newick OUTGROUP events.tsv page.html --gff genes.gff --lineages lineages.tsv
delscan check  page.html [expect.tsv]
```

See `docs/tree.md`.

## Caveats

- No soft clips means no junction reads, so breakpoints are bounded by coverage (`bp_unc`), not resolved.
- If the BAMs were filtered by mapping quality, multi-copy sequence (paralogues, IS elements) reads
  as absent in every sample. Absence in nearly all samples is that artefact, not a deletion.
- Inside masked sequence, zero coverage cannot separate a deletion from divergence too great to
  map. Calls with a high `masked_frac` deserve scepticism.
- Identical read counts under two sample names usually mean the same reads were mapped twice; count
  them once.
- At high coverage the negative-binomial left tail is already somewhat liberal; treat per-window
  p-values as screening statistics.

## License

GPL-3.0-only (GNU General Public License, version 3). See `LICENSE`.

Release v0.3.2 was published under the MIT License, and copies obtained under that license remain under it. Releases from v0.3.3 onward are GPL-3.0-only.
