"""Unit tests for parsimony.py (irreversible deletion-loss parsimony).

Run:  python3 test_parsimony.py
Stdlib only.  Each test is a small hand-checkable tree.
"""

from __future__ import annotations

import sys
import traceback
import unittest

from delscan.tree.parsimony import (
    AMBIGUOUS,
    LOST,
    PRESENT,
    UNKNOWN,
    assign_events,
    count_events,
    is_monophyletic,
)


# --------------------------------------------------------------------------- #
# tiny tree builder: nested tuples -> the data-contract dicts
#   "A"                        a tip named A
#   (("A", "B"), ("C", "D"))   two sister 2-tip clades
# --------------------------------------------------------------------------- #

def build(spec):
    nodes = {}
    tips = {}
    counter = [0]

    def add(sub, parent):
        nid = counter[0]
        counter[0] += 1
        if isinstance(sub, str):
            nodes[nid] = {
                "id": nid,
                "name": sub,
                "parent": parent,
                "children": [],
                "bl": 1.0,
                "support": None,
            }
            if sub in tips:
                raise ValueError(f"duplicate tip name {sub!r}")
            tips[sub] = nid
            return nid
        nodes[nid] = {
            "id": nid,
            "name": None,
            "parent": parent,
            "children": [],
            "bl": 1.0,
            "support": None,
        }
        nodes[nid]["children"] = [add(child, nid) for child in sub]
        return nid

    root = add(spec, None)
    return {"nodes": nodes, "root": root, "tips": tips}


def clade(tree, names):
    """Id of the node whose tip set is exactly `names` (asserts it exists)."""
    want = set(names)
    for nid, node in tree["nodes"].items():
        got = set(tip_set(tree, nid))
        if got == want:
            return nid
    raise AssertionError(f"no node with tip set {sorted(want)}")


def tip_set(tree, nid):
    out = []
    stack = [nid]
    while stack:
        cur = stack.pop()
        kids = tree["nodes"][cur]["children"]
        if kids:
            stack.extend(kids)
        else:
            out.append(tree["nodes"][cur]["name"])
    return out


def states_for(tree, default=PRESENT, **overrides):
    st = {name: default for name in tree["tips"]}
    st.update(overrides)
    return st


# --------------------------------------------------------------------------- #
# 1. clean clade loss
# --------------------------------------------------------------------------- #

def test_01_clean_clade_loss():
    t = build((("A", "B", "C"), ("D", "E")))
    st = states_for(t, A=LOST, B=LOST, C=LOST)
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == clade(t, "ABC"), e
    assert e["branch"] == (t["root"], clade(t, "ABC")), e
    assert e["tips"] == ["A", "B", "C"], e
    assert e["n_lost"] == 3
    assert e["n_unknown"] == 0
    assert e["wildcards"] == []
    assert e["is_terminal"] is False
    assert count_events(t, st) == 1
    assert is_monophyletic(t, "ABC") is True


# --------------------------------------------------------------------------- #
# 2. single private loss
# --------------------------------------------------------------------------- #

def test_02_private_loss():
    t = build((("A", "B", "C"), ("D", "E")))
    st = states_for(t, A=LOST)
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == t["tips"]["A"], e
    assert e["branch"] == (clade(t, "ABC"), t["tips"]["A"]), e
    assert e["tips"] == ["A"]
    assert e["n_lost"] == 1
    assert e["n_unknown"] == 0
    assert e["is_terminal"] is True
    assert is_monophyletic(t, ["A"]) is True


# --------------------------------------------------------------------------- #
# 3. homoplasy: two non-sister clades lost -> 2 events, not 1
# --------------------------------------------------------------------------- #

def test_03_two_separate_clades():
    t = build(((("A", "B"), ("C", "D")), (("E", "F"), ("G", "H"))))
    st = states_for(t, A=LOST, B=LOST, G=LOST, H=LOST)
    ev = assign_events(t, st)
    assert len(ev) == 2, ev
    assert [e["tips"] for e in ev] == [["A", "B"], ["G", "H"]], ev
    assert {e["node"] for e in ev} == {clade(t, "AB"), clade(t, "GH")}
    assert all(e["is_terminal"] is False for e in ev)
    assert all(e["n_lost"] == 2 and e["n_unknown"] == 0 for e in ev)
    # the carriers are not one clade -- this is the point of the test
    assert is_monophyletic(t, "ABGH") is False
    assert is_monophyletic(t, "AB") is True
    assert is_monophyletic(t, "GH") is True


# --------------------------------------------------------------------------- #
# 4. wildcard INSIDE a lost clade is absorbed, does not split the event
# --------------------------------------------------------------------------- #

def test_04_wildcard_inside_block():
    t = build((("A", "B", "C"), ("D", "E")))
    st = states_for(t, A=LOST, B=LOST, C=UNKNOWN)
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == clade(t, "ABC"), e
    assert e["tips"] == ["A", "B", "C"]
    assert e["n_lost"] == 2
    assert e["n_unknown"] == 1
    assert e["wildcards"] == ["C"]
    assert e["is_terminal"] is False


# --------------------------------------------------------------------------- #
# 5. wildcard OUTSIDE any lost clade buys no event
# --------------------------------------------------------------------------- #

def test_05_wildcard_outside_block():
    t = build((("A", "B", "C"), ("D", "E", "F")))
    base = states_for(t, A=LOST, B=LOST, C=LOST)
    with_wild = dict(base, F=UNKNOWN)
    ev_base = assign_events(t, base)
    ev_wild = assign_events(t, with_wild)
    assert len(ev_base) == 1
    assert len(ev_wild) == 1, ev_wild
    assert ev_base == ev_wild, (ev_base, ev_wild)
    assert ev_wild[0]["tips"] == ["A", "B", "C"]
    assert ev_wild[0]["wildcards"] == []
    # and a tree whose only non-present tips are wildcards has no events at all
    assert assign_events(t, states_for(t, F=UNKNOWN, E=AMBIGUOUS)) == []
    # omitted tips default to "unknown": still no events
    assert assign_events(t, {"A": PRESENT}) == []


# --------------------------------------------------------------------------- #
# 6. a "present" tip inside the clade pushes the event below the stem
# --------------------------------------------------------------------------- #

def test_06_present_tip_blocks_stem():
    t = build(((("A", "B"), "C"), ("D", "E")))
    st = states_for(t, A=LOST, B=LOST)  # C present
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == clade(t, "AB"), e
    assert e["node"] != clade(t, "ABC")  # NOT on the clade stem
    assert e["branch"] == (clade(t, "ABC"), clade(t, "AB")), e
    assert e["tips"] == ["A", "B"]
    assert e["is_terminal"] is False

    # same situation with no sub-clade structure: two independent terminal
    # events, since A and B are not each other's closest relatives here.
    t2 = build((("A", "B", "C"), ("D", "E")))
    ev2 = assign_events(t2, states_for(t2, A=LOST, B=LOST))
    assert len(ev2) == 2, ev2
    assert [e["tips"] for e in ev2] == [["A"], ["B"]], ev2
    assert all(e["is_terminal"] is True for e in ev2)


# --------------------------------------------------------------------------- #
# 7. every tip lost -> one event reported ON the root, branch (None, root)
# --------------------------------------------------------------------------- #

def test_07_all_tips_lost_root_case():
    t = build((("A", "B", "C"), ("D", "E")))
    st = states_for(t, default=LOST)
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == t["root"], e
    assert e["branch"] == (None, t["root"]), e
    assert e["tips"] == ["A", "B", "C", "D", "E"]
    assert e["n_lost"] == 5
    assert e["n_unknown"] == 0
    assert e["is_terminal"] is False
    # all informative tips lost, the rest wildcards: still one root event,
    # with the wildcards absorbed and recorded.
    ev2 = assign_events(t, states_for(t, default=LOST, E=UNKNOWN))
    assert len(ev2) == 1
    assert ev2[0]["node"] == t["root"]
    assert ev2[0]["n_lost"] == 4
    assert ev2[0]["wildcards"] == ["E"]
    assert ev2[0]["node_min"] == ev2[0]["node_max"] == t["root"]
    assert ev2[0]["placement_certain"] is True

    # node_max can be the root while the authoritative (conservative) node is
    # deeper: then "branch" is an ordinary branch, and only node_max is rootward.
    t2 = build((("A", "B"), ("C", "D")))
    ev3 = assign_events(t2, states_for(t2, A=LOST, B=LOST, C=UNKNOWN, D=UNKNOWN))
    assert len(ev3) == 1, ev3
    e3 = ev3[0]
    assert e3["node"] == e3["node_min"] == clade(t2, "AB"), e3
    assert e3["branch"] == (t2["root"], clade(t2, "AB")), e3
    assert e3["node_max"] == t2["root"], e3
    assert e3["placement_certain"] is False
    assert e3["wildcards_above"] == ["C", "D"], e3
    # hoisted, the same event lands on the root with the root convention
    h3 = assign_events(
        t2,
        states_for(t2, A=LOST, B=LOST, C=UNKNOWN, D=UNKNOWN),
        hoist_through_wildcards=True,
    )[0]
    assert h3["node"] == t2["root"] and h3["branch"] == (None, t2["root"]), h3


# --------------------------------------------------------------------------- #
# 8. nothing lost -> empty list
# --------------------------------------------------------------------------- #

def test_08_nothing_lost():
    t = build((("A", "B", "C"), ("D", "E")))
    assert assign_events(t, states_for(t)) == []
    assert count_events(t, states_for(t)) == 0


# --------------------------------------------------------------------------- #
# 9. polytomy: 2 of 3 child subtrees entirely lost -> 2 events
# --------------------------------------------------------------------------- #

def test_09_polytomy():
    t = build(((("A", "B"), ("C", "D"), "E"), ("F", "G")))
    poly = clade(t, "ABCDE")
    assert len(t["nodes"][poly]["children"]) == 3
    st = states_for(t, A=LOST, B=LOST, C=LOST, D=LOST)  # E, F, G present
    ev = assign_events(t, st)
    assert len(ev) == 2, ev
    assert [e["node"] for e in ev] == [clade(t, "AB"), clade(t, "CD")], ev
    assert [e["tips"] for e in ev] == [["A", "B"], ["C", "D"]], ev
    assert all(e["branch"][0] == poly for e in ev), ev
    # and if the third child were lost too, the polytomy itself takes 1 event
    st2 = states_for(t, A=LOST, B=LOST, C=LOST, D=LOST, E=LOST)
    ev2 = assign_events(t, st2)
    assert len(ev2) == 1 and ev2[0]["node"] == poly, ev2


# --------------------------------------------------------------------------- #
# 10. "ambiguous" == "unknown" for block forming
# --------------------------------------------------------------------------- #

def test_10_ambiguous_same_as_unknown():
    t = build(((("A", "B"), ("C", "D")), (("E", "F"), ("G", "H"))))
    cases = [
        dict(A=LOST, B=LOST, C=LOST, D=UNKNOWN),       # wildcard in block
        dict(A=LOST, B=UNKNOWN, G=LOST, H=UNKNOWN),    # wildcards in 2 blocks
        dict(A=UNKNOWN, B=UNKNOWN),                    # wildcards only
        dict(E=LOST, F=PRESENT, G=UNKNOWN, H=LOST),    # mixed
    ]
    for case in cases:
        unk = states_for(t, **case)
        amb = states_for(
            t, **{k: (AMBIGUOUS if v == UNKNOWN else v) for k, v in case.items()}
        )
        assert assign_events(t, unk) == assign_events(t, amb), case


# --------------------------------------------------------------------------- #
# extra coverage
# --------------------------------------------------------------------------- #

def test_11_placement_interval_wildcard_sister():
    """Wildcard-only sister clade: placement is an interval, not a point.

    Node AB is all-lost; its sister clade CD is entirely unknown, so ABCD is
    all-lost too and is the deepest branch the loss could sit on.  The default
    (conservative) placement stays on AB's stem; node_max records ABCD; C and D
    are the reason the placement is uncertain, so they land in
    "wildcards_above", not in "wildcards".  One event either way.
    """
    t = build(((("A", "B"), ("C", "D")), (("E", "F"), ("G", "H"))))
    st = states_for(t, A=LOST, B=LOST, C=UNKNOWN, D=AMBIGUOUS)

    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == clade(t, "AB"), e            # conservative by default
    assert e["branch"] == (clade(t, "ABCD"), clade(t, "AB")), e
    assert e["node_min"] == clade(t, "AB"), e
    assert e["node_max"] == clade(t, "ABCD"), e
    assert e["placement_certain"] is False
    assert e["wildcards_above"] == ["C", "D"], e
    assert e["wildcards"] == [], e                   # nothing absorbed inside
    assert e["n_unknown"] == 0
    assert e["tips"] == ["A", "B"]
    assert e["n_lost"] == 2

    # hoisting is still reachable and reports the same interval
    ev2 = assign_events(t, st, hoist_through_wildcards=True)
    assert len(ev2) == 1, ev2
    h = ev2[0]
    assert h["node"] == clade(t, "ABCD"), h
    assert h["node_min"] == clade(t, "AB")
    assert h["node_max"] == clade(t, "ABCD")
    assert h["placement_certain"] is False
    assert h["wildcards"] == ["C", "D"]              # now absorbed inside
    assert h["n_unknown"] == 2
    assert h["wildcards_above"] == ["C", "D"], h
    assert count_events(t, st) == count_events(
        t, st, hoist_through_wildcards=True
    ) == 1


def test_11b_placement_certain_when_no_wildcards_between():
    """node_min == node_max -> placement_certain True, wildcards_above empty."""
    t = build((("A", "B", "C"), ("D", "E")))
    stem = clade(t, "ABC")
    for st in (
        states_for(t, A=LOST, B=LOST, C=LOST),            # clean clade loss
        states_for(t, A=LOST, B=LOST, C=UNKNOWN),         # wildcard inside only
    ):
        ev = assign_events(t, st)
        assert len(ev) == 1, ev
        e = ev[0]
        assert e["node_min"] == e["node_max"] == stem == e["node"], e
        assert e["placement_certain"] is True, e
        assert e["wildcards_above"] == [], e
    # terminal event, nothing uncertain about it
    e = assign_events(t, states_for(t, A=LOST))[0]
    assert e["node_min"] == e["node_max"] == t["tips"]["A"]
    assert e["placement_certain"] is True
    assert e["wildcards_above"] == []
    assert e["is_terminal"] is True


def test_11c_node_max_walks_up_nested_wildcard_sisters():
    """node_max climbs through two wildcard-only sisters, then stops.

    Tree: (((AB, CD), EF), GH).  A,B lost; C,D,E,F all wildcards; G,H present.
    ABCD is all-lost, ABCDEF is all-lost, but the root has informative present
    tips (G, H), so node_max stops at ABCDEF.
    """
    t = build((((("A", "B"), ("C", "D")), ("E", "F")), ("G", "H")))
    st = states_for(
        t, A=LOST, B=LOST, C=UNKNOWN, D=AMBIGUOUS, E=UNKNOWN, F=UNKNOWN
    )
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == e["node_min"] == clade(t, "AB"), e
    assert e["node_max"] == clade(t, "ABCDEF"), e
    assert e["node_max"] != t["root"], e            # stopped below the root
    assert e["placement_certain"] is False
    assert e["wildcards_above"] == ["C", "D", "E", "F"], e
    assert e["wildcards"] == []
    assert e["n_lost"] == 2
    assert e["tips"] == ["A", "B"]
    # hoisted view puts the event on the highest all-lost node
    h = assign_events(t, st, hoist_through_wildcards=True)[0]
    assert h["node"] == clade(t, "ABCDEF")
    assert h["wildcards"] == ["C", "D", "E", "F"]


def test_11d_single_lost_tip_with_wildcards_above():
    """A private loss whose sister clades are unobserved.

    node_min must be the tip itself (terminal branch) and is_terminal must
    describe node_min, not node_max, even though node_max is an internal node.
    """
    t = build(((("A", "B"), ("C", "D")), ("E", "F")))
    st = states_for(t, A=LOST, B=UNKNOWN, C=UNKNOWN, D=AMBIGUOUS)  # E,F present
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    e = ev[0]
    assert e["node"] == e["node_min"] == t["tips"]["A"], e
    assert e["branch"] == (clade(t, "AB"), t["tips"]["A"]), e
    assert e["is_terminal"] is True, e              # describes node_min
    assert e["node_max"] == clade(t, "ABCD"), e
    assert e["placement_certain"] is False
    assert e["tips"] == ["A"]
    assert e["n_lost"] == 1
    assert e["wildcards"] == [] and e["n_unknown"] == 0
    assert e["wildcards_above"] == ["B", "C", "D"], e
    # under hoisting the authoritative node is internal, so is_terminal flips
    h = assign_events(t, st, hoist_through_wildcards=True)[0]
    assert h["node"] == clade(t, "ABCD")
    assert h["is_terminal"] is False
    assert h["node_min"] == t["tips"]["A"]


def test_11e_event_count_invariant_to_the_flag():
    """The default flip changes placement, never the number of events."""
    t1 = build((("A", "B", "C"), ("D", "E")))
    t2 = build(((("A", "B"), ("C", "D")), (("E", "F"), ("G", "H"))))
    t3 = build(((("A", "B"), ("C", "D"), "E"), ("F", "G")))
    t4 = build(((("A", "B"), "C"), ("D", "E")))
    cases = [
        (t1, states_for(t1, A=LOST, B=LOST, C=LOST)),
        (t1, states_for(t1, A=LOST)),
        (t1, states_for(t1, A=LOST, B=LOST, C=UNKNOWN)),
        (t1, states_for(t1, default=LOST)),
        (t1, states_for(t1, default=LOST, E=UNKNOWN)),
        (t1, states_for(t1)),
        (t1, states_for(t1, A=LOST, B=LOST)),
        (t2, states_for(t2, A=LOST, B=LOST, G=LOST, H=LOST)),
        (t2, states_for(t2, A=LOST, B=LOST, C=UNKNOWN, D=AMBIGUOUS)),
        (t2, states_for(t2, A=LOST, B=UNKNOWN, G=LOST, H=UNKNOWN)),
        (t2, states_for(t2, E=LOST, F=PRESENT, G=UNKNOWN, H=LOST)),
        (t3, states_for(t3, A=LOST, B=LOST, C=LOST, D=LOST)),
        (t3, states_for(t3, A=LOST, B=LOST, C=LOST, D=LOST, E=LOST)),
        (t4, states_for(t4, A=LOST, B=LOST)),
    ]
    for i, (t, st) in enumerate(cases):
        a = count_events(t, st)
        b = count_events(t, st, hoist_through_wildcards=True)
        assert a == b, (i, a, b)


def test_12_is_monophyletic_edges():
    t = build(((("A", "B"), ("C", "D")), (("E", "F"), ("G", "H"))))
    assert is_monophyletic(t, "ABCD") is True
    assert is_monophyletic(t, "ABCDEFGH") is True          # the root clade
    assert is_monophyletic(t, ["A", "A", "B"]) is True      # duplicates ignored
    assert is_monophyletic(t, "ABC") is False              # paraphyletic
    assert is_monophyletic(t, "AC") is False
    assert is_monophyletic(t, []) is False
    try:
        is_monophyletic(t, ["A", "Z"])
    except KeyError:
        pass
    else:
        raise AssertionError("expected KeyError for a non-tip name")


def test_13_bad_state_rejected():
    t = build(("A", "B"))
    try:
        assign_events(t, {"A": "LOST", "B": PRESENT})
    except ValueError:
        pass
    else:
        raise AssertionError("expected ValueError for an unknown state string")


def test_14_nested_blocks_not_double_counted():
    """A lost clade nested inside a larger lost clade is one event, not two."""
    t = build(((("A", "B"), ("C", "D")), ("E", "F")))
    st = states_for(t, A=LOST, B=LOST, C=LOST, D=LOST)
    ev = assign_events(t, st)
    assert len(ev) == 1, ev
    assert ev[0]["node"] == clade(t, "ABCD"), ev
    assert ev[0]["n_lost"] == 4


def test_15_deep_tree_no_recursion_error():
    """Caterpillar of 1000 tips: post-order must not blow the stack."""
    n = 1000
    nodes = {}
    tips = {}

    def mk(nid, name, parent, children):
        nodes[nid] = {
            "id": nid,
            "name": name,
            "parent": parent,
            "children": children,
            "bl": 1.0,
            "support": None,
        }

    # internal nodes 0..n-2 form a ladder; internal i has children
    # [tip_i, internal i+1] except the last, which has two tips.
    for i in range(n - 1):
        mk(i, None, i - 1 if i else None, [])
    for i in range(n):
        nid = (n - 1) + i
        tips[f"t{i}"] = nid
        mk(nid, f"t{i}", None, [])
    for i in range(n - 1):
        if i < n - 2:
            kids = [tips[f"t{i}"], i + 1]
        else:
            kids = [tips[f"t{i}"], tips[f"t{i + 1}"]]
        nodes[i]["children"] = kids
        for k in kids:
            nodes[k]["parent"] = i
    t = {"nodes": nodes, "root": 0, "tips": tips}
    st = {f"t{i}": PRESENT for i in range(n)}
    # the two deepest tips are sisters, so one shared loss is expected
    st["t998"] = LOST
    st["t999"] = LOST
    ev = assign_events(t, st)
    assert len(ev) == 1, len(ev)
    assert ev[0]["tips"] == ["t998", "t999"], ev
    assert ev[0]["node"] == n - 2, ev
    # a private loss at the shallowest tip is separate
    st["t0"] = LOST
    assert count_events(t, st) == 2


# --------------------------------------------------------------------------- #

TESTS = [
    ("01 clean clade loss -> 1 event on stem", test_01_clean_clade_loss),
    ("02 single private loss -> 1 terminal event", test_02_private_loss),
    ("03 two non-sister clades -> 2 events, not monophyletic",
     test_03_two_separate_clades),
    ("04 wildcard inside block -> still 1 event, recorded",
     test_04_wildcard_inside_block),
    ("05 wildcard outside block -> no event", test_05_wildcard_outside_block),
    ("06 present tip pushes event below the stem",
     test_06_present_tip_blocks_stem),
    ("07 all tips lost -> 1 event on root, branch (None, root)",
     test_07_all_tips_lost_root_case),
    ("08 nothing lost -> []", test_08_nothing_lost),
    ("09 polytomy, 2 of 3 subtrees lost -> 2 events", test_09_polytomy),
    ("10 ambiguous behaves as unknown", test_10_ambiguous_same_as_unknown),
    ("11 wildcard-only sister -> placement interval, conservative default",
     test_11_placement_interval_wildcard_sister),
    ("11b node_min == node_max -> placement_certain True",
     test_11b_placement_certain_when_no_wildcards_between),
    ("11c node_max climbs nested wildcard sisters, stops at informative present",
     test_11c_node_max_walks_up_nested_wildcard_sisters),
    ("11d single lost tip with wildcards above -> is_terminal follows node_min",
     test_11d_single_lost_tip_with_wildcards_above),
    ("11e event count invariant to hoist_through_wildcards",
     test_11e_event_count_invariant_to_the_flag),
    ("12 is_monophyletic edge cases", test_12_is_monophyletic_edges),
    ("13 invalid state string rejected", test_13_bad_state_rejected),
    ("14 nested lost clades counted once",
     test_14_nested_blocks_not_double_counted),
    ("15 1000-tip caterpillar, no recursion error",
     test_15_deep_tree_no_recursion_error),
]


def main():
    failed = 0
    for label, fn in TESTS:
        try:
            fn()
        except Exception:
            failed += 1
            print(f"FAIL  {label}")
            traceback.print_exc()
        else:
            print(f"pass  {label}")
    print(f"\n{len(TESTS) - failed}/{len(TESTS)} passed")
    return 1 if failed else 0


class TestParsimony(unittest.TestCase):
    def test_cases(self):
        for label, fn in TESTS:
            with self.subTest(label):
                fn()


if __name__ == "__main__":
    sys.exit(main())
