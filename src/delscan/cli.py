#!/usr/bin/env python3
"""
delscan -- find deleted regions (clean zero-coverage gaps) in short-read BAMs,
and genotype them across samples of very different coverage.

Built for ancient DNA mapped end-to-end with `bwa aln`, where SV callers have
nothing to work with (no soft clips, few or no read pairs). The only evidence a
deletion leaves is a stretch of reference that no read covers, so the question
for every gap is: *how unlikely is a gap this long, given this sample's read
density right next to it?* The same gap length means different things at
different coverage, and a fixed threshold on depth cannot tell regions that are
empty from regions that are merely depleted; a read-count model can.

Model
-----
Reads start along the genome at a local rate lambda (starts per bp), estimated
from the unmasked flanks of each interval (2 kb each side by default; on the
upstream side one read length next to the gap is skipped, because reads starting
there would overlap the gap and are depleted by a real deletion). The number of reads expected to overlap an interval of length L is

    mu = lambda * (L + mean_aligned_read_length - 1)

Observed overlap counts are tested against a negative binomial with mean mu.
Its dispersion k is fitted per sample from the genome-wide 500 bp windows that
survive (masked windows, windows touching a zero-coverage run and windows with
poorly covered flanks are dropped, so the count varies by genome and is recorded
as `dispersion_windows` in the scan `.stats.tsv`), each predicted from its own
flanks the same way, so it absorbs whatever
GC/capture/damage unevenness that sample really has instead of assuming
Poisson. With --k-method robust, windows far ABOVE their prediction (pile-ups of
other species' reads on conserved genes in non-MALT BAMs) are clipped when fitting
k and the flank rate is a clipped mean of 250 bp blocks, so a pile-up neither
collapses k nor inflates its neighbours' expectations; the default is unchanged.
p = P(X <= observed | present). For discovery, the E-value is
p * (number of reads in unmasked sequence), the expected number of gaps at
least that extreme genome-wide.

Breakpoint precision: gap edges are the last read end and the next read start,
which sit on average 1/lambda bp outside the true breakpoint. That number is
reported per call (`bp_unc`) -- at 100x / 50 bp reads it is 0.5 bp, at 3x it
is ~17 bp. Low coverage blurs breakpoints a little; it does not inflate a
523 bp deletion into a 17 kb one.

Subcommands
-----------
  scan      one BAM -> candidate gaps with statistics (+ optional read cache)
  merge     many scan outputs -> consensus intervals (BED)
  genotype  one or more BAMs x a BED -> DEL / PRESENT / PARTIAL / NOPOWER
  collate   genotype outputs -> region x sample matrix with group counts
  events    genotype directory + rooted tree -> loss events per locus (irreversible parsimony)
  tree      events table -> self-contained interactive HTML page
  check     validate such a page without a browser
"""

import argparse
import gzip
import math
import os
import re
import sys
import warnings
from collections import defaultdict

import numpy as np

try:
    import pysam
except ImportError:  # only needed when a BAM is actually read
    pysam = None

from . import __version__, version_string  # noqa: F401

# --------------------------------------------------------------------------
# naming


def sample_name(path, pattern=None):
    """Sample name for a BAM: the first group of `pattern` when given and it matches the
    file name, otherwise the file name with pipeline suffixes stripped."""
    base = os.path.basename(path)
    base = re.sub(r"\.bam$", "", base)
    if pattern:
        m = re.search(pattern, base)
        if m:
            return m.group(1) if m.groups() else m.group(0)
    # Strip pipeline suffixes repeatedly and in any order, so that
    # X_udgnone.trimmed.QNAMEfiltered.bam and X_rmdup.QNAMEfiltered.bam
    # both reduce to X.
    changed = True
    while changed:
        changed = False
        for suf in (".QNAMEfiltered", ".trimmed", "_libmerged_add", "_rmdup",
                    "_udgnone", "_udghalf", "_udgfull"):
            if base.endswith(suf):
                base = base[: -len(suf)]
                changed = True
    return base


def bam_base(path):
    b = re.sub(r"\.bam$", "", os.path.basename(path))
    return re.sub(r"_rmdup$", "", b)


# --------------------------------------------------------------------------
# input


def load_reads(bam_path, mapq, cache_dir=None):
    """Return ({contig: (starts, ends)}, {contig: length}); 0-based half-open."""
    name = bam_base(bam_path)
    cache = os.path.join(cache_dir, name + ".reads.npz") if cache_dir else None
    if cache and os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(bam_path):
        z = np.load(cache, allow_pickle=False)
        meta = z["meta"]
        if int(meta[0]) == mapq:
            contigs = [str(c) for c in z["contigs"]]
            lengths = {c: int(l) for c, l in zip(contigs, z["lengths"])}
            reads = {c: (z["s_" + str(i)], z["e_" + str(i)]) for i, c in enumerate(contigs)}
            return reads, lengths
    if pysam is None:
        sys.exit("pysam is required to read BAMs")
    bam = pysam.AlignmentFile(bam_path, "rb")
    lengths = dict(zip(bam.references, bam.lengths))
    buf = {c: ([], []) for c in bam.references}
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_duplicate:
            continue
        if r.mapping_quality < mapq:
            continue
        s, e = r.reference_start, r.reference_end
        if e is None or e <= s:
            continue
        b = buf[r.reference_name]
        b[0].append(s)
        b[1].append(e)
    bam.close()
    reads = {c: (np.asarray(v[0], dtype=np.int32), np.asarray(v[1], dtype=np.int32))
             for c, v in buf.items()}
    if cache:
        os.makedirs(cache_dir, exist_ok=True)
        contigs = list(reads)
        arrs = {}
        for i, c in enumerate(contigs):
            arrs["s_%d" % i], arrs["e_%d" % i] = reads[c]
        tmp = "%s.tmp.%d.npz" % (cache, os.getpid())
        np.savez_compressed(tmp, meta=np.array([mapq]), contigs=np.array(contigs),
                            lengths=np.array([lengths[c] for c in contigs]), **arrs)
        os.replace(tmp, cache)
    return reads, lengths


def read_bed(path):
    out = []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            out.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else "%s:%s-%s" % tuple(f[:3])))
    return out


def mask_arrays(mask_path, lengths):
    masks = {c: np.zeros(L, dtype=bool) for c, L in lengths.items()}
    if mask_path:
        single = len(lengths) == 1
        only = next(iter(lengths))
        for c, s, e, _ in read_bed(mask_path):
            c = only if single else c
            if c in masks:
                masks[c][max(0, s):min(e, lengths[c])] = True
    return masks


def read_gff_genes(path, lengths):
    """[(contig, start0, end, label)] from CDS/gene/RNA features; seqid ignored for 1-contig genomes."""
    if not path:
        return []
    single = len(lengths) == 1
    only = next(iter(lengths))
    keep = {"CDS", "gene", "tRNA", "rRNA", "ncRNA", "misc_RNA"}
    genes, seen = [], set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in keep:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            locus = a.get("Locus") or a.get("locus_tag") or a.get("ID", "")
            nm = a.get("Name") or a.get("gene") or locus
            label = locus if nm == locus else "%s(%s)" % (nm, locus)
            c = only if single else f[0]
            key = (c, int(f[3]), int(f[4]), label)
            if key in seen:
                continue
            seen.add(key)
            genes.append((c, int(f[3]) - 1, int(f[4]), label))
    genes.sort()
    return genes


def read_known(path, lengths):
    """Named intervals (e.g. known RDs) for labelling; whole-contig rows dropped."""
    if not path:
        return []
    single = len(lengths) == 1
    only = next(iter(lengths))
    out = []
    for c, s, e, n in read_bed(path):
        c = only if single else c
        if c in lengths and e - s < 0.5 * lengths[c]:
            out.append((c, s, e, n))
    return sorted(out)


def genes_hit(genes, c, s, e, frac=True):
    """Overlapping features as label[fraction of the feature inside the interval]."""
    hits = []
    for gc, gs, ge, lab in genes:
        if gc != c or ge <= s:
            continue
        if gs >= e:
            break
        f = (min(e, ge) - max(s, gs)) / (ge - gs)
        hits.append("%s[%.2f]" % (lab, f) if frac else lab)
    return ",".join(hits) if hits else "."


# --------------------------------------------------------------------------
# per-contig coverage model


class Contig:
    def __init__(self, name, length, starts, ends, mask):
        self.name, self.L = name, length
        self.mask = mask
        self.s_sorted = np.sort(starts)
        self.e_sorted = np.sort(ends)
        cnt_s = np.bincount(starts, minlength=length + 1)[: length + 1]
        cnt_e = np.bincount(ends, minlength=length + 1)[: length + 1]
        self.depth = np.cumsum(cnt_s - cnt_e)[:length].astype(np.int32)
        um = ~mask
        # prefix sums (index i = sum over [0, i))
        self.cs_start = np.concatenate(([0], np.cumsum(cnt_s[:length] * um)))
        self.cs_unm = np.concatenate(([0], np.cumsum(um)))
        self.cs_cov = np.concatenate(([0], np.cumsum((self.depth > 0) & um)))
        self.cs_dep = np.concatenate(([0], np.cumsum(np.where(um, self.depth, 0).astype(np.int64))))
        self.n_reads = len(starts)
        self.span = (ends - starts) if len(starts) else np.array([0])

    def overlap(self, a, b):
        """Reads overlapping [a, b) -- vectorised."""
        return (np.searchsorted(self.s_sorted, b, "left")
                - np.searchsorted(self.e_sorted, a, "right"))

    def _sum(self, cs, a, b):
        a = np.clip(a, 0, self.L)
        b = np.clip(b, 0, self.L)
        return cs[b] - cs[a]

    ROBUST_BLOCK = 250   # bp per flank block in the robust start rate
    ROBUST_CLIP = 2.5    # blocks above this x the median block rate are dropped

    def flank_rate(self, s, e, mlen, F, robust=False):
        """Start rate and covered fraction in unmasked flanks of [s, e).

        With robust=True the rate is a clipped mean of 250 bp flank blocks (see
        _robust_lam); breadth and the raw counts are unchanged.
        """
        la, lb = s - mlen - F, s - mlen
        ra, rb = e, e + F
        st = self._sum(self.cs_start, la, lb) + self._sum(self.cs_start, ra, rb)
        bp = self._sum(self.cs_unm, la, lb) + self._sum(self.cs_unm, ra, rb)
        cov = self._sum(self.cs_cov, la, lb) + self._sum(self.cs_cov, ra, rb)
        with np.errstate(divide="ignore", invalid="ignore"):
            lam = np.where(bp > 0, st / np.maximum(bp, 1), np.nan)
            brd = np.where(bp > 0, cov / np.maximum(bp, 1), np.nan)
        if robust:
            lam = self._robust_lam(s, e, mlen, F, lam)
        return lam, brd, st, bp

    def _robust_lam(self, s, e, mlen, F, lam_plain):
        """Flank start rate as a clipped mean of 250 bp blocks.

        A pile-up of reads next to an interval (typically other species' reads on a
        conserved gene in a non-MALT BAM) inflates the plain flank rate and so the
        expected count of every interval within the flank distance, which then look
        depleted. Blocks whose rate exceeds ROBUST_CLIP x the median block are dropped
        before averaging. Falls back to the plain rate where no usable block is left.
        """
        B = self.ROBUST_BLOCK
        nb = max(1, F // B)
        s_a, e_a = np.atleast_1d(s), np.atleast_1d(e)
        starts, bps = [], []
        for j in range(nb):
            for lo in (s_a - mlen - F + j * B, e_a + j * B):
                starts.append(self._sum(self.cs_start, lo, lo + B))
                bps.append(self._sum(self.cs_unm, lo, lo + B))
        R, Bp = np.stack(starts, 1).astype(float), np.stack(bps, 1).astype(float)
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            rate = np.where(Bp >= B / 2, R / np.maximum(Bp, 1), np.nan)
            med = np.nanmedian(rate, axis=1)
            keep = np.isfinite(rate) & (rate <= self.ROBUST_CLIP * med[:, None] + 1e-12)
            num = np.sum(np.where(keep, R, 0.0), axis=1)
            den = np.sum(np.where(keep, Bp, 0.0), axis=1)
            lam = np.where(den > 0, num / np.maximum(den, 1.0), np.asarray(lam_plain, dtype=float))
        return lam if np.ndim(lam_plain) else lam[0]

    def mean_depth(self, a, b):
        bp = self._sum(self.cs_unm, a, b)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(bp > 0, self._sum(self.cs_dep, a, b) / np.maximum(bp, 1), np.nan)


class Model:
    """Sample-wide coverage statistics and the dispersion fit."""

    def __init__(self, reads, lengths, masks, flank=2000, win=500, seed=1, robust=False):
        self.robust = bool(robust)
        self.k_clipped = 0
        self.contigs = {c: Contig(c, lengths[c], reads[c][0], reads[c][1], masks[c])
                        for c in lengths}
        spans = np.concatenate([ct.span for ct in self.contigs.values()])
        self.n_reads = sum(ct.n_reads for ct in self.contigs.values())
        self.mlen = float(spans.mean()) if self.n_reads else 0.0
        self.mlen_i = int(round(self.mlen))
        unm_bp = sum(int(ct.cs_unm[-1]) for ct in self.contigs.values())
        unm_st = sum(int(ct.cs_start[-1]) for ct in self.contigs.values())
        self.unmasked_bp = unm_bp
        self.n_eff = unm_st
        self.lam = unm_st / unm_bp if unm_bp else 0.0
        dep = np.concatenate([ct.depth[~ct.mask] for ct in self.contigs.values()])
        self.median_depth = float(np.median(dep)) if dep.size else 0.0
        self.mean_depth = float(dep.mean()) if dep.size else 0.0
        self.breadth = float((dep > 0).mean()) if dep.size else 0.0
        self.flank = flank
        self.k, self.k_windows = self._fit_dispersion(win, seed)

    def _fit_dispersion(self, W, seed):
        """Method-of-moments NB size from flank-predicted window counts."""
        rng = np.random.default_rng(seed)
        mus, obs, nfl = [], [], []
        for ct in self.contigs.values():
            if ct.L < 3 * W + 2 * self.flank:
                continue
            a = np.arange(self.flank + self.mlen_i, ct.L - W - self.flank, W)
            b = a + W
            clean = (ct.cs_unm[b] - ct.cs_unm[a]) == W
            # drop windows touching a zero-coverage run (candidate deletions)
            clean &= (ct.cs_cov[b] - ct.cs_cov[a]) == W
            a, b = a[clean], b[clean]
            lam, brd, st, bp = ct.flank_rate(a, b, self.mlen_i, self.flank, robust=self.robust)
            ok = (brd > 0.98) & (st > 0) & np.isfinite(lam)
            a, b, lam, st = a[ok], b[ok], lam[ok], st[ok]
            mus.append(lam * (W + self.mlen - 1))
            obs.append(ct.overlap(a, b))
            nfl.append(st)
        if not mus:
            return float("inf"), 0
        mu, ob, nf = np.concatenate(mus), np.concatenate(obs).astype(float), np.concatenate(nfl)
        if mu.size > 20000:
            idx = rng.choice(mu.size, 20000, replace=False)
            mu, ob, nf = mu[idx], ob[idx], nf[idx]
        if self.robust:
            k, used = _k_robust(mu, ob, nf)
            self.k_clipped = int(mu.size - used.sum())
            return k, int(used.sum())
        return _k_moments(mu, ob, nf), int(mu.size)

    def describe(self):
        d = {
            "n_reads": self.n_reads, "mean_aligned_len": round(self.mlen, 1),
            "start_rate": "%.5g" % self.lam, "mean_depth": round(self.mean_depth, 2),
            "median_depth": self.median_depth, "breadth_unmasked": round(self.breadth, 4),
            "nb_size_k": "inf" if math.isinf(self.k) else round(self.k, 2),
            "dispersion_windows": self.k_windows, "unmasked_bp": self.unmasked_bp,
        }
        if self.robust:  # only added in robust mode so default outputs are unchanged
            d["k_method"] = "robust"
            d["k_clipped_windows"] = self.k_clipped
        return d


def _k_moments(mu, ob, nf):
    """Method-of-moments NB size from flank-predicted window counts."""
    # Var(obs - mu_hat) = mu + mu^2/k + Var(mu_hat), Var(mu_hat) ~ mu^2/n_flank_starts
    excess = np.mean((ob - mu) ** 2) - np.mean(mu) - np.mean(mu ** 2 / nf)
    inv_k = excess / np.mean(mu ** 2)
    return float("inf") if inv_k <= 1e-4 else 1.0 / inv_k


def _k_robust(mu, ob, nf, z=4.0, rounds=8):
    """Moments estimate after iterative one-sided sigma-clipping.

    The moment estimator squares each window's deviation, so a few windows with a
    pile-up of reads (other species' reads on conserved genes in a non-MALT BAM) can
    dominate it and collapse k, which removes the power to call real deletions.
    Contamination only ADDS reads, so windows more than z standard deviations ABOVE
    their prediction (under the current k) are dropped and k is re-estimated until the
    set is stable. The lower tail, which the deletion test uses, is never trimmed.
    Meant to be paired with the robust flank rate: a pile-up also inflates the
    prediction for its neighbours, which would otherwise look depleted.
    Returns (k, boolean mask of the windows used).
    """
    use = np.ones(mu.size, bool)
    k = _k_moments(mu, ob, nf)
    for _ in range(rounds):
        kk = 1e9 if not math.isfinite(k) else k
        sd = np.sqrt(mu + mu ** 2 / kk)
        new = ~((ob - mu) / np.maximum(sd, 1e-9) > z)
        if new.sum() < 20:       # too few left to estimate anything: keep the last fit
            break
        k2 = _k_moments(mu[new], ob[new], nf[new])
        stable = new.sum() == use.sum()
        use, k = new, k2
        if stable:
            break
    return k, use


def nb_cdf(x, mu, k):
    """P(X <= x), X ~ NB(mean mu, size k); Poisson when k is inf. Scalar."""
    if mu <= 0:
        return 1.0
    x = int(x)
    if math.isinf(k):
        logp = -mu
        tot = math.exp(logp)
        for j in range(x):
            logp += math.log(mu) - math.log(j + 1)
            tot += math.exp(logp)
        return min(1.0, tot)
    logq = math.log(mu / (k + mu))
    logp = k * math.log(k / (k + mu))
    tot = math.exp(logp)
    for j in range(x):
        logp += math.log(j + k) - math.log(j + 1) + logq
        tot += math.exp(logp)
    return min(1.0, tot)


def nb_cdf_log10(x, mu, k):
    p = nb_cdf(x, mu, k)
    if p > 0:
        return math.log10(p)
    # underflow: use the x=0 term, which dominates when p is this small
    if math.isinf(k):
        return (-mu + x * math.log(mu) - math.lgamma(x + 1)) / math.log(10)
    return (k * math.log(k / (k + mu)) + x * math.log(mu / (k + mu))
            + math.lgamma(x + k) - math.lgamma(k) - math.lgamma(x + 1)) / math.log(10)


def runs_le(depth, thr, min_len):
    """[start, end) runs of depth <= thr with length >= min_len."""
    z = (depth <= thr).astype(np.int8)
    d = np.diff(np.concatenate(([0], z, [0])))
    s = np.flatnonzero(d == 1)
    e = np.flatnonzero(d == -1)
    keep = (e - s) >= min_len
    return s[keep], e[keep]


def interval_stats(model, ct, s, e):
    """Statistics for one interval in one sample (shared by scan and genotype)."""
    L = e - s
    lam_loc, flank_brd, flank_st, flank_bp = ct.flank_rate(
        np.array([s]), np.array([e]), model.mlen_i, model.flank, robust=model.robust)
    lam_loc, flank_brd = float(lam_loc[0]), float(flank_brd[0])
    # a flank that is itself mostly gap (adjacent deletion, contig end) cannot predict
    if not np.isfinite(lam_loc) or not np.isfinite(flank_brd) or flank_brd < 0.5:
        lam_used, lam_src = model.lam, "global"
    else:
        lam_used, lam_src = lam_loc, "flank"
    mu = lam_used * (L + model.mlen - 1)
    obs = int(ct.overlap(np.array([s]), np.array([e]))[0])
    breadth = float((ct.depth[s:e] > 0).mean()) if L > 0 else 0.0
    mdep = float(ct.depth[s:e].mean()) if L > 0 else 0.0
    log10p = nb_cdf_log10(obs, mu, model.k)
    masked = float(ct.mask[s:e].mean()) if L > 0 else 0.0
    w = 300
    fl = float(ct.mean_depth(np.array([s - model.mlen_i - w]), np.array([s - model.mlen_i]))[0])
    fr = float(ct.mean_depth(np.array([e + model.mlen_i]), np.array([e + model.mlen_i + w]))[0])
    md = model.median_depth if model.median_depth > 0 else max(model.mean_depth, 1e-9)
    return {
        "length": L, "obs_reads": obs, "exp_reads": mu, "log10p": log10p,
        "breadth": breadth, "mean_depth": mdep, "lambda_src": lam_src,
        "flank_breadth": flank_brd, "flank_depth_L": fl / md if np.isfinite(fl) else float("nan"),
        "flank_depth_R": fr / md if np.isfinite(fr) else float("nan"),
        "masked_frac": masked, "lam_used": lam_used,
    }


def edge_ramp(ct, s, e, flank_mean, cap):
    """bp from the gap edge to where depth recovers to half the flank depth."""
    half = 0.5 * flank_mean
    if not np.isfinite(half) or half <= 0:
        return -1, -1
    left = ct.depth[max(0, s - cap):s][::-1]
    right = ct.depth[e:min(ct.L, e + cap)]
    def first(arr):
        hit = np.flatnonzero(arr >= half)
        return int(hit[0]) if hit.size else cap
    return first(left), first(right)


# --------------------------------------------------------------------------
# scan


SCAN_COLS = ["sample", "contig", "start", "end", "length", "obs_reads", "exp_reads",
             "log10p", "evalue", "bp_unc", "breadth", "flank_depth_L", "flank_depth_R",
             "flank_breadth", "lambda_src", "ramp_L", "ramp_R", "masked_frac", "filter", "caution",
             "known", "genes"]


def fmt(v):
    if isinstance(v, float):
        if not np.isfinite(v):
            return "NA"
        if v != 0 and (abs(v) < 1e-3 or abs(v) >= 1e6):
            return "%.3g" % v
        return "%.4g" % v
    return str(v)


def cmd_scan(a):
    name = a.name or sample_name(a.bam, a.sample_regex)
    reads, lengths = load_reads(a.bam, a.mapq, a.cache)
    masks = mask_arrays(a.mask, lengths)
    genes = read_gff_genes(a.gff, lengths)
    known = read_known(a.known, lengths)
    model = Model(reads, lengths, masks, flank=a.flank, robust=(a.k_method == "robust"))
    rows = []
    for c, ct in model.contigs.items():
        s0, e0 = runs_le(ct.depth, a.max_depth, a.seed_len)
        # merge seeds across short islands holding very few reads (stray reads
        # inside a deletion, a few junction-crossing reads with mismatches)
        merged = []
        for s, e in zip(s0.tolist(), e0.tolist()):
            if merged:
                ps, pe = merged[-1]
                if s - pe <= a.island_bp and int(ct.overlap(np.array([pe]), np.array([s]))[0]) <= a.island_reads:
                    merged[-1] = (ps, e)
                    continue
            merged.append((s, e))
        for s, e in merged:
            if e - s < a.min_len:
                continue
            st = interval_stats(model, ct, s, e)
            ev = (10 ** st["log10p"]) * model.n_eff
            if ev > a.report_evalue:
                continue
            # Each edge is judged against its own flank plateau. A flank that is
            # entirely masked cannot be judged: that is a caution, not a failure.
            cap = max(5 * model.mlen_i, 50)
            flank_ok = [np.isfinite(st["flank_depth_L"]), np.isfinite(st["flank_depth_R"])]
            rl = edge_ramp(ct, s, e, st["flank_depth_L"] * model.median_depth, cap)[0] if flank_ok[0] else -1
            rr = edge_ramp(ct, s, e, st["flank_depth_R"] * model.median_depth, cap)[1] if flank_ok[1] else -1
            flags, caution = [], []
            if ev > a.evalue:
                flags.append("NOT_SIGNIF")
            fl = [v for v, ok in zip((st["flank_depth_L"], st["flank_depth_R"]), flank_ok) if ok]
            if fl and min(fl) < a.min_flank:
                flags.append("LOW_FLANK")
            if max(rl, rr) > a.ramp_mult * model.mlen:
                flags.append("GRADUAL_EDGE")
            if not all(flank_ok):
                caution.append("EDGE_UNTESTED")
            if st["masked_frac"] > a.max_masked:
                caution.append("MASKED")
            if st["lambda_src"] == "global":
                caution.append("FLANK_GAP")
            bp_unc = 1.0 / st["lam_used"] if st["lam_used"] > 0 else float("inf")
            rows.append([name, c, s, e, st["length"], st["obs_reads"], st["exp_reads"],
                         st["log10p"], ev, bp_unc, st["breadth"], st["flank_depth_L"],
                         st["flank_depth_R"], st["flank_breadth"], st["lambda_src"], rl, rr,
                         st["masked_frac"], ";".join(flags) or "PASS", ";".join(caution) or ".",
                         genes_hit(known, c, s, e, frac=False), genes_hit(genes, c, s, e)])
    out = a.out
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out + ".calls.tsv", "w") as fh:
        fh.write("\t".join(SCAN_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(v) for v in r) + "\n")
    with open(out + ".stats.tsv", "w") as fh:
        d = {"sample": name, "bam": os.path.abspath(a.bam), "delscan_version": version_string(),
             "mapq": a.mapq, **model.describe(),
             "n_candidates": len(rows), "n_pass": sum(r[18] == "PASS" for r in rows)}
        fh.write("\t".join(d) + "\n" + "\t".join(str(v) for v in d.values()) + "\n")
    n_pass = sum(r[18] == "PASS" for r in rows)
    sys.stderr.write("%s: %d reads, mean depth %.1f, k=%s, %d candidates, %d PASS\n" % (
        name, model.n_reads, model.mean_depth, model.describe()["nb_size_k"], len(rows), n_pass))


# --------------------------------------------------------------------------
# merge


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


def recip(a0, a1, b0, b1):
    ov = min(a1, b1) - max(a0, b0)
    if ov <= 0:
        return 0.0
    return min(ov / (a1 - a0), ov / (b1 - b0))


def cmd_merge(a):
    calls = []
    for p in a.calls:
        for r in read_tsv(p):
            if a.all_filters or r["filter"] == "PASS":
                calls.append((r["contig"], int(r["start"]), int(r["end"]), r["sample"],
                              float(r["bp_unc"]) if r["bp_unc"] != "NA" else float("inf")))
    calls.sort()
    clusters = []  # each: list of calls; representative = most precise
    for c in calls:
        placed = False
        for cl in reversed(clusters[-50:]):
            rep = min(cl, key=lambda x: x[4])
            if rep[0] == c[0] and recip(rep[1], rep[2], c[1], c[2]) >= a.reciprocal:
                cl.append(c)
                placed = True
                break
        if not placed:
            clusters.append([c])
    with open(a.out, "w") as fh:
        fh.write("#contig\tstart\tend\tregion_id\tn_samples\tsamples\tstart_range\tend_range\trep_sample\n")
        for i, cl in enumerate(clusters, 1):
            rep = min(cl, key=lambda x: x[4])
            samples = sorted({x[3] for x in cl})
            fh.write("%s\t%d\t%d\tDS%04d\t%d\t%s\t%d-%d\t%d-%d\t%s\n" % (
                rep[0], rep[1], rep[2], i, len(samples), ",".join(samples),
                min(x[1] for x in cl), max(x[1] for x in cl),
                min(x[2] for x in cl), max(x[2] for x in cl), rep[3]))
    sys.stderr.write("%d calls -> %d regions\n" % (len(calls), len(clusters)))


# --------------------------------------------------------------------------
# genotype


GT_COLS = ["sample", "region_id", "contig", "start", "end", "length", "genotype", "obs_reads",
           "exp_reads", "ratio", "log10p_present", "breadth", "flank_breadth", "lambda_src",
           "masked_frac", "sample_mean_depth"]


def genotype_call(st, alpha, min_ratio_present, max_breadth_del):
    ratio = st["obs_reads"] / st["exp_reads"] if st["exp_reads"] > 0 else float("nan")
    p = 10 ** st["log10p"]
    if np.isfinite(ratio) and ratio >= min_ratio_present:
        return "PRESENT", ratio
    if p < alpha:
        return ("DEL" if st["breadth"] <= max_breadth_del else "PARTIAL"), ratio
    return "NOPOWER", ratio


def cmd_genotype(a):
    regions = read_bed(a.bed)
    out = open(a.out, "w") if a.out != "-" else sys.stdout
    out.write("\t".join(GT_COLS) + "\n")
    for bam in a.bams:
        name = sample_name(bam, a.sample_regex)
        reads, lengths = load_reads(bam, a.mapq, a.cache)
        masks = mask_arrays(a.mask, lengths)
        model = Model(reads, lengths, masks, flank=a.flank, robust=(a.k_method == "robust"))
        single = len(lengths) == 1
        only = next(iter(lengths))
        for c, s, e, rid in regions:
            cc = only if single else c
            ct = model.contigs[cc]
            st = interval_stats(model, ct, s, e)
            gt, ratio = genotype_call(st, a.alpha, a.present_ratio, a.del_breadth)
            row = [name, rid, c, s, e, e - s, gt, st["obs_reads"], st["exp_reads"], ratio,
                   st["log10p"], st["breadth"], st["flank_breadth"], st["lambda_src"],
                   st["masked_frac"], model.mean_depth]
            out.write("\t".join(fmt(v) for v in row) + "\n")
        extra = (", robust: %d of %d windows used, %d clipped" % (
            model.k_windows, model.k_windows + model.k_clipped, model.k_clipped)) if model.robust else ""
        sys.stderr.write("%s genotyped at %d regions (k=%s%s)\n" % (
            name, len(regions), model.describe()["nb_size_k"], extra))
        del model, reads
    if out is not sys.stdout:
        out.close()


# --------------------------------------------------------------------------
# collate


def cmd_collate(a):
    rows = []
    for p in a.genotypes:
        rows.extend(read_tsv(p))
    groups = {}
    if a.groups:
        for r in read_tsv(a.groups):
            vals = list(r.values())
            groups[vals[0]] = vals[1]
            groups[sample_name(vals[0])] = vals[1]
    samples = []
    for r in rows:
        if r["sample"] not in samples:
            samples.append(r["sample"])
    if a.order:
        order = [l.strip() for l in open(a.order) if l.strip()]
        samples = [s for s in order if s in samples] + [s for s in samples if s not in order]
    regions, seen = [], set()
    for r in rows:
        key = r["region_id"]
        if key not in seen:
            seen.add(key)
            regions.append((r["region_id"], r["contig"], r["start"], r["end"], r["length"]))
    gt = {(r["region_id"], r["sample"]): r["genotype"] for r in rows}
    glist = sorted(set(groups.get(s, "ungrouped") for s in samples))
    code = {"DEL": "D", "PRESENT": ".", "PARTIAL": "p", "NOPOWER": "?"}
    with open(a.out, "w") as fh:
        head = ["region_id", "contig", "start", "end", "length"]
        head += ["%s_DEL/called" % g for g in glist] + samples
        fh.write("\t".join(head) + "\n")
        for rid, c, s, e, L in regions:
            cnt = []
            for g in glist:
                ss = [x for x in samples if groups.get(x, "ungrouped") == g]
                d = sum(gt.get((rid, x)) == "DEL" for x in ss)
                called = sum(gt.get((rid, x)) in ("DEL", "PRESENT") for x in ss)
                cnt.append("%d/%d" % (d, called))
            fh.write("\t".join([rid, c, s, e, L] + cnt + [code.get(gt.get((rid, x), ""), "NA") for x in samples]) + "\n")
    sys.stderr.write("matrix: %d regions x %d samples -> %s  (D=DEL .=PRESENT p=PARTIAL ?=NOPOWER)\n" % (
        len(regions), len(samples), a.out))


# --------------------------------------------------------------------------


def cmd_events(a):
    from .tree import events_run
    events_run.main(a.tree, a.outgroup, a.genotype_dir, a.out)


def cmd_tree(a):
    from .tree import tree_html
    tree_html.run(a.tree, a.outgroup, a.events, a.out, gff=a.gff, lineages=a.lineages,
                  tiers=tuple(t for t in a.tiers.split(",") if t), title=a.title)


def cmd_check(a):
    from .tree import validate_html
    validate_html.main(a.page, a.expect)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=version_string())
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--mapq", type=int, default=30, help="minimum MAPQ [30]")
        p.add_argument("--mask", help="BED of repeat/unmappable sequence, excluded from rate estimates and flagged")
        p.add_argument("--flank", type=int, default=2000, help="flank bp each side for the local read rate [2000]")
        p.add_argument("--cache", help="directory for per-BAM read caches (.npz), reused by later steps")
        p.add_argument("--sample-regex", help="regex whose first group is the sample name, applied to the BAM "
                       "file name before the default suffix stripping")
        p.add_argument("--k-method", choices=("moments", "robust"), default="moments",
                       help="how k and the expected counts are estimated. 'moments' (default) is the original "
                            "estimator. 'robust' clips pile-up windows when fitting k and uses a clipped-mean flank "
                            "rate, for non-MALT BAMs where other species' reads pile up on conserved genes "
                            "[moments]")

    p = sub.add_parser("scan", help="call candidate deleted regions in one BAM")
    p.add_argument("bam")
    p.add_argument("-o", "--out", required=True, help="output prefix")
    p.add_argument("--name", help="sample name [derived from file name]")
    p.add_argument("--gff", help="GFF3 to annotate overlapped genes")
    p.add_argument("--known", help="BED of named known regions (e.g. RDs) to label calls with")
    p.add_argument("--max-depth", type=int, default=0, help="depth counted as 'no coverage' [0]")
    p.add_argument("--seed-len", type=int, default=20, help="minimum zero run used as a seed [20]")
    p.add_argument("--island-bp", type=int, default=500, help="merge seeds across islands up to this long [500]")
    p.add_argument("--island-reads", type=int, default=2, help="...holding at most this many reads [2]")
    p.add_argument("--min-len", type=int, default=100, help="minimum reported gap length [100]")
    p.add_argument("--evalue", type=float, default=0.01, help="E-value for PASS [0.01]")
    p.add_argument("--report-evalue", type=float, default=10.0, help="do not report gaps with E above this [10]")
    p.add_argument("--min-flank", type=float, default=0.2, help="flank depth / sample median depth for PASS [0.2]")
    p.add_argument("--ramp-mult", type=float, default=3.0, help="edge ramp longer than this x read length -> GRADUAL_EDGE [3]")
    p.add_argument("--max-masked", type=float, default=0.5, help="masked fraction above which -> MASKED [0.5]")
    common(p)
    p.set_defaults(func=cmd_scan)

    p = sub.add_parser("merge", help="cluster scan calls across samples into consensus regions")
    p.add_argument("calls", nargs="+", help="*.calls.tsv from scan")
    p.add_argument("-o", "--out", required=True, help="output BED")
    p.add_argument("--reciprocal", type=float, default=0.5, help="reciprocal overlap to cluster [0.5]")
    p.add_argument("--all-filters", action="store_true", help="use all calls, not just PASS")
    p.set_defaults(func=cmd_merge)

    p = sub.add_parser("genotype", help="test BAM(s) for deletion at every BED interval")
    p.add_argument("bed")
    p.add_argument("bams", nargs="+")
    p.add_argument("-o", "--out", default="-")
    p.add_argument("--alpha", type=float, default=1e-3, help="P(this few reads | present) below which absence is called [1e-3]")
    p.add_argument("--present-ratio", type=float, default=0.5, help="observed/expected reads at or above which PRESENT [0.5]")
    p.add_argument("--del-breadth", type=float, default=0.2, help="max breadth for DEL rather than PARTIAL [0.2]")
    common(p)
    p.set_defaults(func=cmd_genotype)

    p = sub.add_parser("collate", help="genotype tables -> region x sample matrix")
    p.add_argument("genotypes", nargs="+")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--groups", help="TSV: sample<TAB>group (header line expected)")
    p.add_argument("--order", help="file of sample names, one per line, for column order")
    p.set_defaults(func=cmd_collate)

    p = sub.add_parser("events", help="place each locus's losses on a rooted tree (irreversible parsimony)")
    p.add_argument("tree", help="newick tree")
    p.add_argument("outgroup", help="tip to root the tree on")
    p.add_argument("genotype_dir", help="directory of genotype TSVs, one per sample, same regions and unique region ids")
    p.add_argument("out", help="output events TSV")
    p.set_defaults(func=cmd_events)

    p = sub.add_parser("tree", help="render the interactive deletion-tree page from an events TSV")
    p.add_argument("tree", help="newick tree")
    p.add_argument("outgroup", help="tip to root the tree on")
    p.add_argument("events", help="events TSV from `delscan events`")
    p.add_argument("out", help="output HTML")
    p.add_argument("--gff", help="GFF3 to label genes")
    p.add_argument("--lineages", help="TSV of tip lineage labels")
    p.add_argument("--tiers", default="confirmed,provisional", help="evidence tiers to draw [confirmed,provisional]")
    p.add_argument("--title", help="page title")
    p.set_defaults(func=cmd_tree)

    p = sub.add_parser("check", help="validate a page from `delscan tree` without a browser")
    p.add_argument("page", help="HTML from `delscan tree`")
    p.add_argument("expect", nargs="?", help="optional TSV: name<TAB>start<TAB>expected_lost_tips")
    p.set_defaults(func=cmd_check)

    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
