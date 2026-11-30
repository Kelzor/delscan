"""Validate the generated page without a browser.

Re-implements the page's collapse / roll-up logic in Python and asserts the property
that matters: with clades collapsed, no event may be silently dropped. Every active
event must be reachable at exactly one drawn marker.
"""
from __future__ import annotations

import json
import math
import re
import sys

def main(path, expect_path=None):
    html = open(path).read()

    m = re.search(r'<script id="data" type="application/json">(.*?)</script>', html, re.S)
    assert m, "embedded JSON block not found"
    D = json.loads(m.group(1))
    print("payload parses: %d nodes, %d loci, %d events, %d tips"
          % (len(D["nodes"]), len(D["loci"]), len(D["events"]), D["meta"]["n_tips"]))
    # An empty payload must fail loudly: a crashed upstream step once produced a page
    # that was structurally perfect and completely empty, and every assertion passed.
    assert D["loci"], "no loci embedded -- did the events step fail?"
    assert D["events"], "no events embedded -- did the events step fail?"
    assert len(D["events"]) >= len(D["loci"]), "fewer events than loci"

    N = {n["i"]: n for n in D["nodes"]}
    for n in N.values():
        n["kids"] = []
    for n in D["nodes"]:
        if n["p"] >= 0:
            N[n["p"]]["kids"].append(n["i"])
    LOCI = {l["id"]: l for l in D["loci"]}

    # structural checks
    roots = [n["i"] for n in D["nodes"] if n["p"] < 0]
    assert roots == [D["root"]], "exactly one root expected, got %s" % roots
    tips = [n for n in D["nodes"] if not n["kids"]]
    assert len(tips) == D["meta"]["n_tips"], "tip count mismatch"
    assert len(N[D["root"]]["kids"]) == 2, "tree should be rooted (2 children at root)"
    for e in D["events"]:
        assert e["n"] in N, "event on unknown node %s" % e["n"]
        assert e["r"] in LOCI, "event for unknown locus %s" % e["r"]
    print("structure ok: single root with 2 children, every event references a real node and locus")

    # every HTML placeholder was substituted
    assert "__DATA__" not in html and "__TITLE__" not in html, "unsubstituted placeholder"
    for tag in ("<svg", 'id="panel"', 'id="tier"', 'id="collapse"'):
        assert tag in html, "missing %s" % tag
    print("page scaffolding ok")


    def active(tier="both", maxev=5, minbp=0, genesonly=False, certonly=False,
               showroot=False):
        out = []
        for e in D["events"]:
            L = LOCI[e["r"]]
            if e["n"] == D["root"] and not showroot:
                continue  # tree-wide losses mark no branch; hidden by default
            if tier == "confirmed" and L["tier"] != "confirmed":
                continue
            if L["nev"] > maxev or L["len"] < minbp:
                continue
            if genesonly and not L["genes"]:
                continue
            if certonly and not e["cert"]:
                continue
            out.append(e)
        return out


    def collapse_and_rollup(evs):
        by_node = {}
        for e in evs:
            by_node.setdefault(e["n"], []).append(e)

        has = {}

        def walk_has(i):
            h = i in by_node
            for k in N[i]["kids"]:
                if walk_has(k):
                    h = True
            has[i] = h
            return h
        walk_has(D["root"])

        collapsed = set()

        def walk_col(i):
            if not N[i]["kids"]:
                return
            if not has[i]:
                collapsed.add(i)
                return
            for k in N[i]["kids"]:
                walk_col(k)
        walk_col(D["root"])

        visible = []

        def walk_vis(i):
            visible.append(i)
            if not N[i]["kids"] or i in collapsed:
                return
            for k in N[i]["kids"]:
                walk_vis(k)
        walk_vis(D["root"])
        vis = set(visible)

        agg = {}
        for nid, lst in by_node.items():
            a = nid
            while a >= 0 and a not in vis:
                a = N[a]["p"]
            assert a >= 0, "event on node %s has no visible ancestor" % nid
            agg.setdefault(a, []).extend(lst)
        return collapsed, visible, agg, by_node


    print()
    for label, kw in (("default (confirmed+provisional, <=5 events)", {}),
                      ("confirmed only", {"tier": "confirmed"}),
                      ("all event counts", {"maxev": 200}),
                      ("certain placement only", {"certonly": True}),
                      (">=1000 bp", {"minbp": 1000})):
        evs = active(**kw)
        collapsed, visible, agg, by_node = collapse_and_rollup(evs)
        drawn = sum(len(v) for v in agg.values())
        rows = sum(1 for i in visible if not N[i]["kids"] or i in collapsed)
        assert drawn == len(evs), "%s: %d events but %d drawn" % (label, len(evs), drawn)
        print("%-42s %4d events  %3d markers  %3d collapsed  %3d rows tall  all events reachable"
              % (label, len(evs), len(agg), len(collapsed), rows))

    # optional: loci that must be present with known placements, from a TSV given as the
    # second argument (name<TAB>start<TAB>expected_lost_tips); skipped when not given
    print()
    EXPECT = {}
    if expect_path:
        for line in open(expect_path):
            if line.strip() and not line.startswith("#"):
                name, start, n_lost = line.rstrip("\n").split("\t")[:3]
                EXPECT[name] = (int(start), int(n_lost))
    for name, (start, n_lost) in EXPECT.items():
        hits = [l for l in D["loci"] if l["s"] == start]
        if not hits:
            print("  %-9s NOT EMBEDDED at %d (tier filtered out?)" % (name, start))
            continue
        L = hits[0]
        evs = [e for e in D["events"] if e["r"] == L["id"]]
        biggest = max(evs, key=lambda e: e["lost"])
        ok = biggest["lost"] == n_lost
        print("  %-9s %-11s %d event(s), largest = %d lost tips (expected %d) %s"
              % (name, L["tier"], L["nev"], biggest["lost"], n_lost, "ok" if ok else "MISMATCH"))

    print("\nall assertions passed")
