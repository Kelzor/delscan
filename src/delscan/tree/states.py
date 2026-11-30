"""Tip-name resolution and per-tip state calling for `delscan events`.

Two jobs, both of which are easy to get quietly wrong:

1. Resolving phylogeny tip labels to delscan sample names. The rule is exact
   match, else match with all underscores removed -- and nothing else. Prefix
   matching and trailing-accession matching both look reasonable and are both
   unsafe on real data: `Sample_12_A` and `Sample_12_B` are different
   genomes sharing the prefix `Sample_12`, so a prefix matcher binds the wrong
   genome to the tip; and `X1`/`X2` carry no trailing accession at all, so
   an accession matcher silently drops them.

2. Calling presence/absence per tip from the observed/expected read ratio rather
   than from delscan's genotype class. A merged interval wider than one genome's
   actual gap gets classed PARTIAL even when that genome is cleanly deleted, so
   the class column under-reports real losses. The ratio does not have that
   problem. NOPOWER still comes from the class, because that is a statement about
   statistical power rather than about the ratio.

Standard library only.
"""

from __future__ import annotations

import csv
import glob
import os

LOST = "lost"
PRESENT = "present"
UNKNOWN = "unknown"
AMBIGUOUS = "ambiguous"

# o/e thresholds. Established in this project by the empty-vs-depleted work:
# a real deletion sits at o/e ~0, an intact locus near 1, and the band between
# is where coverage-depletion windows live.
LOST_MAX = 0.10
PRESENT_MIN = 0.40


# --------------------------------------------------------------------------
# name resolution


def _norm(name):
    return name.replace("_", "")


def resolve_names(tip_names, sample_names):
    """Map tree tip labels to delscan sample names.

    Returns (mapping, unmatched_tips, unused_samples) where mapping is
    tip -> sample. Raises ValueError if the normalisation is not collision-free
    on either side, because then a silent mis-binding is possible and the caller
    must be told rather than handed a plausible-looking wrong answer.
    """
    tips = list(tip_names)
    samples = list(sample_names)

    for label, names in (("tip", tips), ("sample", samples)):
        seen = {}
        for n in names:
            seen.setdefault(_norm(n), []).append(n)
        clashes = {k: v for k, v in seen.items() if len(v) > 1}
        if clashes:
            raise ValueError(
                "%s names are not collision-free once underscores are removed, "
                "so resolution would be ambiguous: %s" % (label, clashes))

    by_exact = {s: s for s in samples}
    by_norm = {_norm(s): s for s in samples}

    mapping, unmatched = {}, []
    for t in tips:
        s = by_exact.get(t) or by_norm.get(_norm(t))
        if s is None:
            unmatched.append(t)
        else:
            mapping[t] = s

    used = set(mapping.values())
    unused = [s for s in samples if s not in used]
    return mapping, unmatched, unused


# --------------------------------------------------------------------------
# genotype ingestion


def _num(v, default=float("nan")):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def load_genotypes(paths):
    """Read delscan genotype TSVs.

    `paths` may name files, globs, or directories (every *.tsv inside is read).
    Returns {region_id: {sample: row_dict}}. Later files win on collision, which
    matters when a region was genotyped in more than one run.
    """
    files = []
    for p in paths:
        if os.path.isdir(p):
            files.extend(sorted(glob.glob(os.path.join(p, "*.tsv"))))
        else:
            hits = sorted(glob.glob(p))
            files.extend(hits if hits else [p])

    out = {}
    for f in files:
        with open(f, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rid = row.get("region_id")
                sample = row.get("sample")
                if not rid or not sample:
                    continue
                out.setdefault(rid, {})[sample] = row
    return out, files


def call_state(row, lost_max=LOST_MAX, present_min=PRESENT_MIN):
    """One tip's state at one locus, from the o/e ratio."""
    if row is None:
        return UNKNOWN
    if row.get("genotype") == "NOPOWER":
        return UNKNOWN
    oe = _num(row.get("ratio"))
    if oe != oe:  # NaN
        return UNKNOWN
    if oe < lost_max:
        return LOST
    if oe > present_min:
        return PRESENT
    return AMBIGUOUS


def states_for_region(region_rows, mapping, **kw):
    """{tip: state} for one locus, keyed by tree tip label.

    Tips whose sample is absent from this locus's rows come back UNKNOWN, which
    is the honest answer: the genome was not measured here.
    """
    return {tip: call_state(region_rows.get(sample), **kw)
            for tip, sample in mapping.items()}


# --------------------------------------------------------------------------
# per-locus evidence


def sharpness(region_rows, lost_max=LOST_MAX, present_min=PRESENT_MIN):
    """Empty-vs-depleted ratio over genomes that had power.

    For a real deletion the count of genomes that are *empty* equals the count
    that are merely *depleted* -- a locus is either there or gone. Ratios above
    about 1.15 mark a coverage-depletion window instead.

    Genomes without power are excluded. Including them inflates the denominator
    and can condemn a real locus: one deletion in this project scored 1.80 with
    them in and 1.00 with them out, and inspection by eye confirmed the locus.
    Returns (ratio, n_empty, n_depleted); ratio is None when nothing is empty.
    """
    oes = []
    for row in region_rows.values():
        if row.get("genotype") == "NOPOWER":
            continue
        oe = _num(row.get("ratio"))
        if oe == oe:
            oes.append(oe)
    n_empty = sum(1 for x in oes if x < lost_max)
    n_dep = sum(1 for x in oes if x < present_min)
    return (None if n_empty == 0 else n_dep / n_empty), n_empty, n_dep


def pan_absent_fraction(region_rows):
    """Fraction of genomes with power at this locus that are empty.

    Pan-absence is the one artefact class the sharpness test cannot see, because it
    is *perfectly* sharp: if every genome is empty then nothing is merely depleted,
    so n_depleted/n_empty is 1.00, which is exactly the signature of a clean
    deletion. What it actually means is that no genome maps there -- duplicated or
    repetitive reference sequence, made invisible by the MAPQ>=30 prefilter that
    discards multi-mapping reads before delscan ever sees them. Paralogue pairs
    (cysA2/cysA3, sseC1/sseC2), the 13E12 repeat family, transposases and pks12 all
    show up this way.

    A deletion shared by every genome in the tree is also phylogenetically empty:
    it marks no branch. Returns (fraction, n_empty, n_powered).
    """
    oes = []
    for row in region_rows.values():
        if row.get("genotype") == "NOPOWER":
            continue
        oe = _num(row.get("ratio"))
        if oe == oe:
            oes.append(oe)
    if not oes:
        return 0.0, 0, 0
    n_empty = sum(1 for x in oes if x < LOST_MAX)
    return n_empty / len(oes), n_empty, len(oes)


def masked_fraction(region_rows):
    """Largest masked fraction reported for this locus (it is a locus property,
    but is carried per row)."""
    vals = [_num(r.get("masked_frac"), 0.0) for r in region_rows.values()]
    return max(vals) if vals else 0.0


# Thresholds for "is this one genome's emptiness credible", calibrated so that every
# empty genome of a set of established, independently verified deletions passes, with
# margin: the interval is essentially blank, the flanks are covered, and the p-value
# is deep.
STRONG_MAX_BREADTH = 0.40    # the interval must be essentially blank
STRONG_MAX_LOG10P = -15.0    # enough reads expected for the test to mean anything
STRONG_MIN_FLANK = 0.70      # flanks must themselves be covered, or nothing is testable


def call_strength(row):
    """'strong' or 'weak' for a single genome called lost.

    This is the per-genome question -- is *this* genome's emptiness credible -- and it
    is the one that should decide a call. Sharpness cannot answer it: sharpness is a
    property of the locus across all genomes, so a genuine deletion sitting in a
    depletion-prone region gets a terrible sharpness value through no fault of its
    own, and rejecting on that basis would discard real private deletions.

    `lambda_src` is a hard requirement. When the flanks are themselves empty delscan
    cannot estimate a local read rate and falls back to the genome-wide one, so the
    expected count is whole-genome average coverage applied to this window. That is
    exactly what happens to a small interval nested inside a large deletion: the
    flanks are gone because the deletion removed them, and "0 observed against 179.6
    expected" is then a statement about average coverage, not about this locus. Such
    a call is never strong, however deep its p-value looks.
    """
    if row.get("lambda_src") not in (None, "", "flank"):
        return "weak"
    breadth = _num(row.get("breadth"), 1.0)
    log10p = _num(row.get("log10p_present"), 0.0)
    flank = _num(row.get("flank_breadth"), 0.0)
    if (breadth <= STRONG_MAX_BREADTH and log10p <= STRONG_MAX_LOG10P
            and flank >= STRONG_MIN_FLANK):
        return "strong"
    return "weak"


def tier_from_counts(n_empty, n_dep, n_powered, n_strong, masked,
                     sharp_max=1.15, masked_max=0.5, pan_max=0.9,
                     n_lost_global=0, global_max=0.5):
    """The single definition of the evidence tier. Both callers use this.

    The locus-level and per-genome evidence are a **conjunction**, not a hierarchy,
    and getting that wrong costs real findings in both directions:

    * Locus-level disqualifications come first, because they make *every* call at
      the locus uninterpretable -- pan-absence (nothing maps here at all) and heavy
      masking (deletion and divergence cannot be separated).
    * Then, if the locus is clean (sharpness within tolerance, i.e. nothing else in
      the panel is even partially depleted here), a call needs no heroics: there is
      no competing explanation to rule out. Demanding strong per-genome statistics
      as well would penalise small deletions in modest coverage purely for being
      small -- a 250 bp deletion at 14x gives a log10 p near -10, which is thoroughly convincing yet short of any fixed deep threshold.
    * Only when the locus is *dirty* does the per-genome evidence have to carry the
      weight, because then there is a competing explanation. A genome that is
      demonstrably blank with covered flanks and a deep p-value overcomes a bad
      neighbourhood; a genome with a modest p-value in a region where a hundred
      others are also depleted does not.

    So sharpness never vetoes a strong call, and never has to be trusted alone.

    Returns (tier, flags, sharpness_or_None, pan_fraction).
    """
    pan = (n_empty / n_powered) if n_powered else 0.0
    sharp = (n_dep / n_empty) if n_empty else None

    flags = []
    if n_powered and pan >= pan_max:
        flags.append("pan_absent=%.2f" % pan)
    if masked >= masked_max:
        flags.append("masked=%.2f" % masked)
    if n_empty == 0:
        flags.append("no_empty_genome")
    gfrac = (n_lost_global / n_empty) if n_empty else 0.0
    uncalibrated = gfrac > global_max
    if uncalibrated:
        flags.append("global_lambda=%.2f" % gfrac)
    dirty = sharp is not None and sharp > sharp_max
    if dirty:
        flags.append("sharpness=%.2f" % sharp)
    if n_empty and n_strong == 0 and (dirty or uncalibrated):
        flags.append("no_strong_call")

    if (n_powered and pan >= pan_max) or masked >= masked_max or n_empty == 0:
        return "rejected", flags, sharp, pan
    # A locus whose lost calls mostly rest on the global read rate cannot be
    # confirmed: the fallback inflates the expected count, which deflates o/e, which
    # makes more genomes look empty and drags sharpness *towards* 1.00. So the
    # sharpness value is biased in the reassuring direction precisely when it is
    # least trustworthy, and it must not be the thing that confirms the locus.
    if not dirty and not uncalibrated:
        return "confirmed", flags, sharp, pan
    if n_strong == 0:
        return "rejected", flags, sharp, pan
    return "provisional", flags, sharp, pan


def evidence_tier(region_rows, **kw):
    """tier_from_counts applied to one locus's rows."""
    ratio, n_empty, n_dep = sharpness(region_rows)
    _, _, n_pow = pan_absent_fraction(region_rows)
    masked = masked_fraction(region_rows)
    lost_rows = [r for r in region_rows.values() if call_state(r) == LOST]
    n_strong = sum(1 for r in lost_rows if call_strength(r) == "strong")
    n_lost_global = sum(1 for r in lost_rows
                        if r.get("lambda_src") not in (None, "", "flank"))
    tier, flags, sharp, pan = tier_from_counts(
        n_empty, n_dep, n_pow, n_strong, masked, n_lost_global=n_lost_global, **kw)
    return tier, flags, sharp, masked
