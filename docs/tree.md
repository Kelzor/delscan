# Deletion losses mapped onto a phylogeny (`delscan events`, `delscan tree`, `delscan check`)

The code lives in `src/delscan/tree/` and uses only the standard library. Takes the per-sample genotype tables
from `delscan genotype` and a rooted tree, places each locus's losses on branches, and renders
a self-contained interactive page.

```bash
# 1. map losses onto branches
delscan events <tree.newick> <outgroup> <genotype_dir> events.tsv

# 2. render the interactive page
delscan tree <tree.newick> <outgroup> events.tsv out.html \
    --gff genes.gff --lineages lineages.tsv --tiers confirmed,provisional --title "..."

# 3. check the page without a browser (optional second argument: TSV of
#    name<TAB>start<TAB>expected_lost_tips for loci that must be present)
delscan check out.html [expect.tsv]

# tests (from a checkout)
python -m unittest discover -s tests
```

`<genotype_dir>` holds one `genotype` TSV per sample, all genotyped at the same region set, with
region ids that are unique across the whole set (see the main README on `DS####` ids). Tip labels
are resolved to sample names by exact match, else match with all underscores removed, and nothing
else (prefix and accession matching are unsafe).

## Irreversible parsimony

Deleted sequence cannot be regained, so the minimum number of events at a locus is the number of
maximal monophyletic blocks of lost tips, not the Fitch minimum. `parsimony.py` implements that and
treats "no statistical power" as a wildcard: a wildcard tip is absorbed into a block it falls
inside but can never create or extend one. Placement is reported as an interval (`node_min`
conservative, `node_max` rootward) with `placement_certain` when they coincide.

## The tree must be rooted

An unrooted IQ-TREE file has an arbitrary root, and a deletion shared by a clade that the arbitrary
root splits shatters into many events. Always pass an outgroup; `reroot` preserves total tree length
and all bipartitions.

## Evidence tiers

`states.tier_from_counts` is the single definition. A locus is `rejected` when it is mostly
empty everywhere (pan-absence: reference sequence nothing maps to), heavily masked, or has nothing
empty. Otherwise locus-level cleanliness and per-genome strength are a conjunction: on a clean
locus (nothing else is partly depleted) modest per-genome evidence suffices; on a dirty locus at
least one genome must have a strong call. Calls that relied on the global read rate (because the
local flank was itself deleted) count as weak.

## The page

Self-contained and offline. Filters: tier, max events per locus, minimum size, gene-overlap only,
certain placement only, and a free-text search over locus, gene and carrier names. Clicking a
marker lists that branch's losses; clicking a locus highlights its branches and carriers. Loci with
more events than the "max events/locus" setting are hidden by default, so a recurrent locus
(many independent losses) needs that control raised. Partly depleted tips are drawn amber and
no-power tips grey when a locus is selected.

## Known gaps

- No nested-interval suppression: a small window inside a larger deletion in the same genome is
  reported as a separate locus for that genome.
- `breadth` is a poor criterion for windows shorter than one read.
- Collapse state and filters are not in the URL, so a view cannot be shared by link.
