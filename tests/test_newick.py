"""Unit tests for newick.py.  Run with: python3 test_newick.py"""

import os
import sys
import unittest

from delscan.tree.newick import (
    is_rooted,
    parse_newick,
    postorder,
    preorder,
    reroot,
    tips_of,
    total_length,
    write_newick,
)

HAND = "((A:1,B:2)90/95:3,(C:4,D:5)80/80:6,E:7);"


def clade_sets(tree):
    """The set of tip-name-sets over every internal node (the topology)."""
    return {
        frozenset(tips_of(tree, nid))
        for nid in tree["nodes"]
        if tree["nodes"][nid]["children"]
    }


def edge_splits(tree):
    """The unrooted bipartitions, one per branch (every non-root node).

    This is the quantity rerooting must leave exactly alone: a branch's split
    does not care which end of it is the parent.  Splitting one branch in two
    and merging two branches both leave the *set* of splits untouched, because
    the halves (and the merged pair) carry the same bipartition.
    """
    allt = frozenset(tree["tips"])
    out = set()
    for nid, nd in tree["nodes"].items():
        if nd["parent"] is None:
            continue
        side = frozenset(tips_of(tree, nid))
        out.add(frozenset((side, allt - side)))
    return out


class TestHandWrittenTree(unittest.TestCase):
    """Literal parent/child/bl/support values for a tree small enough to check."""

    def setUp(self):
        self.t = parse_newick(HAND)

    def test_node_count_and_tips(self):
        self.assertEqual(len(self.t["nodes"]), 8)
        self.assertEqual(set(self.t["tips"]), {"A", "B", "C", "D", "E"})

    def test_ids_are_postorder(self):
        # creation order for "((A,B),(C,D),E)" is A B AB C D CD E root
        self.assertEqual(postorder(self.t), [0, 1, 2, 3, 4, 5, 6, 7])
        self.assertEqual(self.t["tips"], {"A": 0, "B": 1, "C": 3, "D": 4, "E": 6})
        self.assertEqual(self.t["root"], 7)

    def test_literal_node_values(self):
        n = self.t["nodes"]
        self.assertEqual(
            n[0],
            {"id": 0, "name": "A", "parent": 2, "children": [], "bl": 1.0,
             "support": None},
        )
        self.assertEqual(
            n[1],
            {"id": 1, "name": "B", "parent": 2, "children": [], "bl": 2.0,
             "support": None},
        )
        self.assertEqual(
            n[2],
            {"id": 2, "name": None, "parent": 7, "children": [0, 1], "bl": 3.0,
             "support": "90/95"},
        )
        self.assertEqual(
            n[3],
            {"id": 3, "name": "C", "parent": 5, "children": [], "bl": 4.0,
             "support": None},
        )
        self.assertEqual(
            n[4],
            {"id": 4, "name": "D", "parent": 5, "children": [], "bl": 5.0,
             "support": None},
        )
        self.assertEqual(
            n[5],
            {"id": 5, "name": None, "parent": 7, "children": [3, 4], "bl": 6.0,
             "support": "80/80"},
        )
        self.assertEqual(
            n[6],
            {"id": 6, "name": "E", "parent": 7, "children": [], "bl": 7.0,
             "support": None},
        )
        self.assertEqual(
            n[7],
            {"id": 7, "name": None, "parent": None, "children": [2, 5, 6],
             "bl": 0.0, "support": None},
        )

    def test_polytomy_at_root(self):
        self.assertEqual(len(self.t["nodes"][self.t["root"]]["children"]), 3)
        self.assertFalse(is_rooted(self.t))

    def test_tips_of(self):
        self.assertEqual(tips_of(self.t, 2), {"A", "B"})
        self.assertEqual(tips_of(self.t, 5), {"C", "D"})
        self.assertEqual(tips_of(self.t, 6), {"E"})
        self.assertEqual(tips_of(self.t, 7), {"A", "B", "C", "D", "E"})

    def test_total_length(self):
        self.assertAlmostEqual(total_length(self.t), 28.0, places=12)
        self.assertAlmostEqual(total_length(self.t, 2), 3.0, places=12)  # 1 + 2
        self.assertAlmostEqual(total_length(self.t, 5), 9.0, places=12)  # 4 + 5
        self.assertEqual(total_length(self.t, 6), 0.0)  # a tip has no subtree

    def test_preorder(self):
        self.assertEqual(preorder(self.t), [7, 2, 0, 1, 5, 3, 4, 6])

    def test_write_exact_string(self):
        self.assertEqual(write_newick(self.t), HAND)

    def test_bad_node_id(self):
        with self.assertRaises(ValueError):
            tips_of(self.t, 999)
        with self.assertRaises(ValueError):
            total_length(self.t, 999)


class TestParsing(unittest.TestCase):

    def test_whitespace_and_newlines(self):
        t = parse_newick("(\n  (A:1 ,\tB:2)\n 90/95 :3 ,\n C:4\n)\n;\n")
        self.assertEqual(set(t["tips"]), {"A", "B", "C"})
        self.assertEqual(clade_sets(t), {frozenset("AB"), frozenset("ABC")})

    def test_no_trailing_semicolon(self):
        t = parse_newick("(A:1,B:2)")
        self.assertEqual(set(t["tips"]), {"A", "B"})

    def test_comments_are_stripped(self):
        t = parse_newick("[a header](A[note]:1,B:2[&rate=3])[tail]90:4;")
        self.assertEqual(set(t["tips"]), {"A", "B"})
        self.assertEqual(t["nodes"][t["tips"]["A"]]["bl"], 1.0)
        self.assertEqual(t["nodes"][t["root"]]["support"], "90")
        self.assertEqual(t["nodes"][t["root"]]["bl"], 0.0)  # root bl forced to 0

    def test_nested_comment(self):
        t = parse_newick("(A[outer [inner] still]:1,B:2);")
        self.assertEqual(set(t["tips"]), {"A", "B"})

    def test_quoted_names(self):
        t = parse_newick("('Mycobacterium bovis (AF2122)':1,'it''s here':2);")
        self.assertEqual(
            set(t["tips"]), {"Mycobacterium bovis (AF2122)", "it's here"}
        )
        # quoted names survive a round-trip
        t2 = parse_newick(write_newick(t))
        self.assertEqual(set(t2["tips"]), set(t["tips"]))

    def test_odd_but_real_tip_names(self):
        text = "(_2001_1111:0.1,(__2222:0.2,ABC_61_62:0.3)100/100:0.4,Country_zoo__3333:0.5);"
        t = parse_newick(text)
        self.assertEqual(
            set(t["tips"]),
            {"_2001_1111", "__2222", "ABC_61_62", "Country_zoo__3333"},
        )
        # underscores stay underscores, they do not become spaces
        self.assertNotIn("_2001 1111", t["tips"])

    def test_non_numeric_internal_labels(self):
        t = parse_newick("((A:1,B:2)100/100:3,(C:4,D:5)87.5/92:6);")
        sups = sorted(
            n["support"] for n in t["nodes"].values() if n["support"] is not None
        )
        self.assertEqual(sups, ["100/100", "87.5/92"])

    def test_numeric_internal_labels_kept_as_strings(self):
        t = parse_newick("((A:1,B:2)100:3,(C:4,D:5)0.98:6);")
        sups = {
            n["support"] for n in t["nodes"].values() if n["support"] is not None
        }
        self.assertEqual(sups, {"100", "0.98"})

    def test_scientific_notation_lengths(self):
        t = parse_newick("(A:1e-5,B:2.5E-06);")
        self.assertEqual(t["nodes"][t["tips"]["A"]]["bl"], 1e-5)
        self.assertEqual(t["nodes"][t["tips"]["B"]]["bl"], 2.5e-6)

    def test_missing_lengths_default_to_zero(self):
        t = parse_newick("((A,B),C);")
        self.assertEqual(
            [n["bl"] for n in t["nodes"].values()], [0.0] * len(t["nodes"])
        )

    def test_big_polytomy(self):
        t = parse_newick("(A:1,B:2,C:3,D:4,E:5,F:6,G:7);")
        self.assertEqual(len(t["nodes"][t["root"]]["children"]), 7)
        self.assertAlmostEqual(total_length(t), 28.0, places=12)

    def test_single_tip(self):
        t = parse_newick("A;")
        self.assertEqual(t["tips"], {"A": 0})
        self.assertFalse(is_rooted(t))
        self.assertEqual(total_length(t), 0.0)

    def test_deep_ladder_does_not_blow_the_stack(self):
        depth = 4000  # far past sys.getrecursionlimit()
        s = "t0:1"
        for i in range(1, depth + 1):
            s = f"({s},t{i}:1):1"
        t = parse_newick(s + ";")
        self.assertEqual(len(t["tips"]), depth + 1)
        self.assertEqual(len(postorder(t)), len(t["nodes"]))
        self.assertEqual(write_newick(parse_newick(write_newick(t))), write_newick(t))


class TestErrors(unittest.TestCase):

    def test_unbalanced_open_paren(self):
        with self.assertRaises(ValueError) as cm:
            parse_newick("((A:1,B:2):3,C:4;")
        self.assertIn("unbalanced parentheses", str(cm.exception))

    def test_unbalanced_close_paren(self):
        with self.assertRaises(ValueError) as cm:
            parse_newick("((A:1,B:2):3,C:4));")
        self.assertIn("unbalanced parentheses", str(cm.exception))

    def test_duplicate_tip_name(self):
        with self.assertRaises(ValueError) as cm:
            parse_newick("((A:1,B:2):3,A:4);")
        self.assertIn("duplicate tip name", str(cm.exception))
        self.assertIn("'A'", str(cm.exception))

    def test_duplicate_quoted_tip_name(self):
        with self.assertRaises(ValueError):
            parse_newick("('x y':1,'x y':2);")

    def test_empty_tree(self):
        for bad in ("", "   ", ";", "\n;\n", "[only a comment]"):
            with self.assertRaises(ValueError) as cm:
                parse_newick(bad)
            self.assertIn("empty tree", str(cm.exception))

    def test_empty_group(self):
        with self.assertRaises(ValueError):
            parse_newick("((),A);")

    def test_bad_branch_length(self):
        with self.assertRaises(ValueError) as cm:
            parse_newick("(A:abc,B:2);")
        self.assertIn("not a number", str(cm.exception))

    def test_missing_branch_length(self):
        with self.assertRaises(ValueError):
            parse_newick("(A:,B:2);")

    def test_unterminated_quote(self):
        with self.assertRaises(ValueError):
            parse_newick("('A:1,B:2);")

    def test_unterminated_comment(self):
        with self.assertRaises(ValueError):
            parse_newick("(A[oops:1,B:2);")

    def test_two_trees(self):
        with self.assertRaises(ValueError):
            parse_newick("(A:1,B:2)(C:3,D:4);")

    def test_non_string_input(self):
        with self.assertRaises(ValueError):
            parse_newick(None)

    def test_unknown_outgroup(self):
        t = parse_newick(HAND)
        with self.assertRaises(ValueError) as cm:
            reroot(t, "Z")
        self.assertIn("not a tip", str(cm.exception))

    def test_internal_node_is_not_a_valid_outgroup(self):
        t = parse_newick("((A:1,B:2)clade:3,C:4);")
        with self.assertRaises(ValueError):
            reroot(t, "clade")

    def test_single_node_tree_cannot_be_rerooted(self):
        with self.assertRaises(ValueError):
            reroot(parse_newick("A;"), "A")


class TestRoundTrip(unittest.TestCase):

    CASES = [
        HAND,
        "(A:1,B:2,C:3);",
        "((A:0.5,B:0.25)100/100:0.125,('odd name':1e-7,D:0)87.5/92:3,E:4);",
        "((_2001_1111:0.0000767368,__2222:0.0000010000)100/100:0.0001,"
        "(Country_zoo__3333:0.5,ABC_61_62:0.25)0/97:0.0000010000);",
        "((A,B),(C,D),E);",
    ]

    def test_round_trip(self):
        for text in self.CASES:
            with self.subTest(text=text):
                t1 = parse_newick(text)
                s1 = write_newick(t1)
                t2 = parse_newick(s1)
                # same tip set
                self.assertEqual(set(t1["tips"]), set(t2["tips"]))
                # same topology
                self.assertEqual(clade_sets(t1), clade_sets(t2))
                # same branch lengths, keyed by the clade below the branch
                bl1 = {
                    frozenset(tips_of(t1, n)): t1["nodes"][n]["bl"]
                    for n in t1["nodes"]
                }
                bl2 = {
                    frozenset(tips_of(t2, n)): t2["nodes"][n]["bl"]
                    for n in t2["nodes"]
                }
                self.assertEqual(bl1, bl2)
                # same support labels
                sup1 = {
                    frozenset(tips_of(t1, n)): t1["nodes"][n]["support"]
                    for n in t1["nodes"]
                }
                sup2 = {
                    frozenset(tips_of(t2, n)): t2["nodes"][n]["support"]
                    for n in t2["nodes"]
                }
                self.assertEqual(sup1, sup2)
                # and the string itself is stable
                self.assertEqual(s1, write_newick(t2))

    def test_lengths_round_trip_exactly(self):
        text = "(A:0.0000767368,B:1.0000000000000002,C:1e-300);"
        t1 = parse_newick(text)
        t2 = parse_newick(write_newick(t1))
        for name in ("A", "B", "C"):
            self.assertEqual(
                t1["nodes"][t1["tips"][name]]["bl"],
                t2["nodes"][t2["tips"][name]]["bl"],
            )
        self.assertEqual(t1["nodes"][t1["tips"]["A"]]["bl"], 0.0000767368)


class TestReroot(unittest.TestCase):
    """The hand-written tree, where the expected answer can be reasoned out."""

    def setUp(self):
        self.t = parse_newick(HAND)

    def test_reroot_on_E_literal_structure(self):
        # E's stem is 7; the new root sits at its midpoint, so both halves
        # are 3.5.  The old root keeps three neighbours (AB, CD, new root)
        # so it is NOT suppressed.
        r = reroot(self.t, "E")
        self.assertTrue(is_rooted(r))
        root = r["nodes"][r["root"]]
        self.assertEqual(len(root["children"]), 2)
        kid_sets = [tips_of(r, c) for c in root["children"]]
        self.assertIn({"E"}, kid_sets)
        self.assertIn({"A", "B", "C", "D"}, kid_sets)
        e = r["nodes"][r["tips"]["E"]]
        self.assertAlmostEqual(e["bl"], 3.5, places=12)
        other = [c for c in root["children"] if c != e["id"]][0]
        self.assertAlmostEqual(r["nodes"][other]["bl"], 3.5, places=12)
        # the old root is still a trifurcation-turned-bifurcation holding AB|CD
        self.assertEqual(
            sorted(len(r["nodes"][c]["children"]) for c in root["children"]), [0, 2]
        )
        # the AB and CD branches kept their lengths and their support labels
        by_clade = {
            frozenset(tips_of(r, n)): r["nodes"][n] for n in r["nodes"]
        }
        self.assertAlmostEqual(by_clade[frozenset("AB")]["bl"], 3.0, places=12)
        self.assertEqual(by_clade[frozenset("AB")]["support"], "90/95")
        self.assertAlmostEqual(by_clade[frozenset("CD")]["bl"], 6.0, places=12)
        self.assertEqual(by_clade[frozenset("CD")]["support"], "80/80")

    def test_reroot_preserves_total_length(self):
        before = total_length(self.t)
        for name in ("A", "B", "C", "D", "E"):
            with self.subTest(outgroup=name):
                r = reroot(self.t, name)
                self.assertAlmostEqual(total_length(r), before, delta=1e-9)
                self.assertEqual(set(r["tips"]), set(self.t["tips"]))
                # the bipartitions are exactly what they were
                self.assertEqual(edge_splits(r), edge_splits(self.t))
                self.assertTrue(is_rooted(r))
                root_kids = r["nodes"][r["root"]]["children"]
                self.assertIn(r["tips"][name], root_kids)

    def test_reroot_changes_clades_only_as_required(self):
        # Rooting on E adds exactly one clade: the complement of {E}.
        r = reroot(self.t, "E")
        self.assertEqual(
            clade_sets(r),
            clade_sets(self.t) | {frozenset("ABCD")},
        )
        # Rooting on A: the clade {A,B} survives (as B's sister via the flip is
        # the old AB node, whose tip set is now everything but A... ) -- state
        # it exactly: the unrooted splits are preserved, read from the A side.
        ra = reroot(self.t, "A")
        self.assertEqual(
            clade_sets(ra),
            {
                frozenset("ABCDE"),  # the new root
                frozenset("BCDE"),  # complement of the outgroup A
                frozenset("CDE"),  # the old root, now below the old AB node
                frozenset("CD"),
            },
        )

    def test_flipped_branches_keep_their_lengths(self):
        # Rooting on A flips A's parent (the AB node) and the old root.
        # The edge AB--oldroot had length 3; it must still be 3, now running
        # downward from the AB node to the old root.
        r = reroot(self.t, "A")
        ab_node = r["nodes"][r["tips"]["B"]]["parent"]
        self.assertEqual(tips_of(r, ab_node), {"B", "C", "D", "E"})
        old_root = [c for c in r["nodes"][ab_node]["children"]
                    if tips_of(r, c) == {"C", "D", "E"}][0]
        self.assertAlmostEqual(r["nodes"][old_root]["bl"], 3.0, places=12)
        # and the support label travelled with the edge
        self.assertEqual(r["nodes"][old_root]["support"], "90/95")
        # B still hangs off the AB node at length 2
        self.assertAlmostEqual(r["nodes"][r["tips"]["B"]]["bl"], 2.0, places=12)
        # A is half of its old stem
        self.assertAlmostEqual(r["nodes"][r["tips"]["A"]]["bl"], 0.5, places=12)

    def test_degree_two_old_root_is_suppressed(self):
        # ((A:1,B:2):3,C:4);  total 10.  Root on A:
        #   new root -> A:0.5 and AB:0.5
        #   AB keeps B:2 and, after the old root is suppressed, C:3+4=7
        t = parse_newick("((A:1,B:2)95:3,C:4);")
        self.assertTrue(is_rooted(t))
        self.assertAlmostEqual(total_length(t), 10.0, places=12)
        r = reroot(t, "A")
        self.assertEqual(len(r["nodes"]), 5)  # A B C + AB + new root
        self.assertAlmostEqual(total_length(r), 10.0, places=12)
        self.assertAlmostEqual(r["nodes"][r["tips"]["A"]]["bl"], 0.5, places=12)
        self.assertAlmostEqual(r["nodes"][r["tips"]["B"]]["bl"], 2.0, places=12)
        self.assertAlmostEqual(r["nodes"][r["tips"]["C"]]["bl"], 7.0, places=12)
        ab = r["nodes"][r["tips"]["B"]]["parent"]
        self.assertAlmostEqual(r["nodes"][ab]["bl"], 0.5, places=12)
        # the merged A|BC... edge is now terminal (it leads to tip C), so the
        # "95" label is dropped: a tip's label is its name
        self.assertIsNone(r["nodes"][r["tips"]["C"]]["support"])
        self.assertIsNone(r["nodes"][ab]["support"])
        self.assertEqual(edge_splits(r), edge_splits(t))

    def test_degree_two_old_root_suppressed_from_the_other_side(self):
        # same tree rooted on C: new root -> C:2 and AB:2+3=5
        t = parse_newick("((A:1,B:2)95:3,C:4);")
        r = reroot(t, "C")
        self.assertEqual(len(r["nodes"]), 5)
        self.assertAlmostEqual(total_length(r), 10.0, places=12)
        self.assertAlmostEqual(r["nodes"][r["tips"]["C"]]["bl"], 2.0, places=12)
        ab = r["nodes"][r["tips"]["A"]]["parent"]
        self.assertAlmostEqual(r["nodes"][ab]["bl"], 5.0, places=12)
        self.assertEqual(r["nodes"][ab]["support"], "95")

    def test_two_tip_tree(self):
        t = parse_newick("(A:1,B:2);")
        r = reroot(t, "A")
        self.assertAlmostEqual(total_length(r), 3.0, places=12)
        self.assertEqual(set(r["tips"]), {"A", "B"})
        self.assertTrue(is_rooted(r))

    def test_reroot_is_idempotent_in_topology(self):
        for text in (HAND, "((A:1,B:2)95:3,C:4);",
                     "(((A:1,B:2):3,(C:4,D:5):6):7,(E:8,F:9):10);"):
            for name in parse_newick(text)["tips"]:
                with self.subTest(text=text, outgroup=name):
                    t = parse_newick(text)
                    r1 = reroot(t, name)
                    r2 = reroot(r1, name)
                    self.assertEqual(clade_sets(r1), clade_sets(r2))
                    self.assertEqual(preorder_shape(r1), preorder_shape(r2))
                    self.assertAlmostEqual(
                        total_length(r2), total_length(t), delta=1e-9
                    )

    def test_reroot_does_not_mutate_the_input(self):
        t = parse_newick(HAND)
        snapshot = write_newick(t)
        reroot(t, "E")
        self.assertEqual(write_newick(t), snapshot)

    def test_rerooted_tree_round_trips(self):
        r = reroot(self.t, "E")
        r2 = parse_newick(write_newick(r))
        self.assertEqual(clade_sets(r), clade_sets(r2))
        self.assertEqual(
            {frozenset(tips_of(r, n)): r["nodes"][n]["bl"] for n in r["nodes"]},
            {frozenset(tips_of(r2, n)): r2["nodes"][n]["bl"] for n in r2["nodes"]},
        )

    def test_ids_stay_postorder_after_reroot(self):
        r = reroot(self.t, "A")
        self.assertEqual(postorder(r), sorted(r["nodes"]))
        self.assertEqual(postorder(r), list(range(len(r["nodes"]))))
        for nid, nd in r["nodes"].items():
            self.assertEqual(nd["id"], nid)
            if nd["parent"] is not None:
                self.assertIn(nid, r["nodes"][nd["parent"]]["children"])
            for c in nd["children"]:
                self.assertEqual(r["nodes"][c]["parent"], nid)
        self.assertIsNone(r["nodes"][r["root"]]["parent"])
        self.assertEqual(r["nodes"][r["root"]]["bl"], 0.0)


def preorder_shape(tree):
    """A canonical, root-anchored shape string, independent of child order."""
    nodes = tree["nodes"]
    rendered = {}
    for nid in postorder(tree):
        if nodes[nid]["children"]:
            rendered[nid] = (
                "(" + ",".join(sorted(rendered.pop(c) for c in nodes[nid]["children"]))
                + ")"
            )
        else:
            rendered[nid] = nodes[nid]["name"] or ""
    return rendered[tree["root"]]


if __name__ == "__main__":
    unittest.main(verbosity=2)
