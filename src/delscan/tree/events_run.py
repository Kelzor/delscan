"""Full reconstruction: map every deletion locus onto the branches of a rooted tree.

Implements the `delscan events` subcommand. Run it where the genotype
TSVs live; it is memory-lean enough for hundreds of genomes x thousands of loci.

    delscan events <tree.newick> <outgroup> <genotype_dir> <out.tsv>
"""
from __future__ import annotations

import collections
import csv
import glob
import os
import sys

from . import newick, parsimony, states

LOST_MAX, PRESENT_MIN = states.LOST_MAX, states.PRESENT_MIN


def main(tree_path, outgroup, geno_dir, out_path):
    tree = newick.reroot(newick.parse_newick(open(tree_path).read()), outgroup)
    print("tree: %d tips, rooted=%s, outgroup=%s"
          % (len(tree["tips"]), newick.is_rooted(tree), outgroup))

    files = sorted(glob.glob(os.path.join(geno_dir, "*.tsv")))
    print("genotype files: %d" % len(files))

    # region -> {sample: state}, plus per-region accumulators, built streaming
    st = collections.defaultdict(dict)
    meta = {}
    n_empty = collections.Counter()
    n_dep = collections.Counter()
    n_pow = collections.Counter()
    n_strong = collections.Counter()
    n_lost_global = collections.Counter()
    masked = {}
    samples = set()

    for f in files:
        with open(f, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rid, sample = row["region_id"], row["sample"]
                samples.add(sample)
                s = states.call_state(row, LOST_MAX, PRESENT_MIN)
                st[rid][sample] = s
                if s == states.LOST:
                    if states.call_strength(row) == "strong":
                        n_strong[rid] += 1
                    if row.get("lambda_src") not in (None, "", "flank"):
                        n_lost_global[rid] += 1
                if rid not in meta:
                    meta[rid] = (row["contig"], int(row["start"]), int(row["end"]),
                                 int(row["length"]))
                    masked[rid] = 0.0
                try:
                    mf = float(row["masked_frac"])
                except (TypeError, ValueError):
                    mf = 0.0
                if mf > masked[rid]:
                    masked[rid] = mf
                if row["genotype"] != "NOPOWER":
                    try:
                        oe = float(row["ratio"])
                    except (TypeError, ValueError):
                        continue
                    n_pow[rid] += 1
                    if oe < LOST_MAX:
                        n_empty[rid] += 1
                    if oe < PRESENT_MIN:
                        n_dep[rid] += 1
    print("regions: %d   samples: %d" % (len(st), len(samples)))

    mapping, unmatched, unused = states.resolve_names(tree["tips"], sorted(samples))
    print("tips resolved: %d/%d   tips without data: %d   samples not in tree: %d"
          % (len(mapping), len(tree["tips"]), len(unmatched), len(unused)))
    if unmatched:
        print("  tips without data: %s" % ", ".join(sorted(unmatched)))
    if unused:
        print("  samples not in tree (dropped): %s" % ", ".join(sorted(unused)))

    nodes = tree["nodes"]

    def depth_of(nid):
        d = 0
        while nodes[nid]["parent"] is not None:
            nid = nodes[nid]["parent"]
            d += 1
        return d

    cols = ["region_id", "contig", "start", "end", "length", "n_events", "event_index",
            "node", "parent", "depth", "n_tips_below", "n_lost", "is_terminal",
            "placement_certain", "node_max", "n_wildcards_above", "branch_support",
            "branch_length", "sharpness", "n_empty", "n_depleted", "n_powered",
            "pan_absent_frac", "masked_frac", "n_strong_calls", "n_lost_global_lambda",
            "n_ambiguous", "n_nopower", "ambiguous_tips", "nopower_tips",
            "tier", "tier_reasons",
            "carriers"]
    rows_written = 0
    per_region_events = {}

    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for rid in sorted(st, key=lambda r: (meta[r][0], meta[r][1], meta[r][2])):
            contig, start, end, length = meta[rid]
            tip_states = {tip: st[rid].get(sample, states.UNKNOWN)
                          for tip, sample in mapping.items()}
            events = parsimony.assign_events(tree, tip_states)
            # Tips that are neither clearly present nor clearly lost. Without these
            # the page silently omits genomes that look empty by eye in a browser --
            # a tip at o/e 0.2 renders identically to one at o/e 1.0 -- which is
            # exactly how the viewer came to disagree with an IGV inspection.
            amb_tips = sorted(t for t, v in tip_states.items()
                              if v == states.AMBIGUOUS)
            npw_tips = sorted(t for t, v in tip_states.items()
                              if v == states.UNKNOWN)
            per_region_events[rid] = len(events)
            ne, nd, npw, nstr = n_empty[rid], n_dep[rid], n_pow[rid], n_strong[rid]
            tier, reasons, sharp, pan = states.tier_from_counts(
                ne, nd, npw, nstr, masked[rid], n_lost_global=n_lost_global[rid])

            for k, e in enumerate(sorted(events, key=lambda x: -x["n_lost"]), 1):
                nid = e["node"]
                nd_ = nodes[nid]
                below = newick.tips_of(tree, nid)
                w.writerow([
                    rid, contig, start, end, length, len(events), k,
                    nid, nd_["parent"] if nd_["parent"] is not None else "", depth_of(nid),
                    len(below), e["n_lost"], int(e["is_terminal"]),
                    int(e["placement_certain"]), e["node_max"], len(e["wildcards_above"]),
                    nd_["support"] or "", "%.10g" % nd_["bl"],
                    ("%.2f" % sharp) if sharp is not None else "NA", ne, nd, npw,
                    "%.3f" % pan, "%.2f" % masked[rid], nstr, n_lost_global[rid],
                    len(amb_tips), len(npw_tips),
                    ";".join(amb_tips), ";".join(npw_tips),
                    tier, ";".join(reasons),
                    ";".join(sorted(t for t in below if tip_states.get(t) == states.LOST)),
                ])
                rows_written += 1

    print("wrote %d event rows for %d regions -> %s" % (rows_written, len(st), out_path))
    hist = collections.Counter(per_region_events.values())
    print("regions by event count: %s"
          % ", ".join("%d event(s): %d regions" % kv for kv in sorted(hist.items())[:10]))
    print("regions with 0 events: %d" % hist.get(0, 0))
