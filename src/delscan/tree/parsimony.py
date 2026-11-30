"""Irreversible (Camin-Sokal) parsimony for genomic deletion loci.

A deletion cannot be undone: once a stretch of sequence is gone from a lineage,
every descendant of that lineage lacks it.  The minimum number of independent
loss events for a locus is therefore the number of *maximal monophyletic blocks
of "lost" tips* on the tree -- not the Fitch score, which would happily pay for
a regain.

Tip states
----------
"lost"       sequence absent
"present"    sequence there
"unknown"    no statistical power at this locus in this genome
"ambiguous"  partially depleted; could be either

"unknown" and "ambiguous" are treated identically here: both are *wildcards*.
A wildcard neither confirms nor breaks an all-lost block.  It is absorbed into a
block it falls inside (and recorded, so a caller can display the uncertainty),
but it can never create or extend a block on its own: a node with no informative
"lost" descendant is never all-lost, however many wildcards sit below it.

A wildcard-only sister clade makes the *placement* of an event uncertain without
changing the number of events: the loss could sit on the block's own stem or, if
the unobserved genomes also lack the sequence, on some ancestor of it.  Events
therefore report an interval -- "node_min" (conservative: the MRCA of the lost
tips) through "node_max" (the deepest all-lost ancestor once wildcards are
absorbed) -- and "node"/"branch" give the authoritative placement, node_min by
default.  The conservative end is the default on purpose: hoisting would assert
that a genome we could not call carries a deletion never observed in it.

Data contract (produced by a separate module)
---------------------------------------------
    node = {"id": int, "name": str|None, "parent": int|None,
            "children": list[int], "bl": float, "support": str|None}
    tree = {"nodes": dict[int, node], "root": int, "tips": dict[str, int]}

The tree is assumed rooted.  Polytomies anywhere below the root are fine.

Standard library only.
"""

from __future__ import annotations

__all__ = [
    "LOST",
    "PRESENT",
    "UNKNOWN",
    "AMBIGUOUS",
    "VALID_STATES",
    "WILDCARD_STATES",
    "assign_events",
    "count_events",
    "is_monophyletic",
]

LOST = "lost"
PRESENT = "present"
UNKNOWN = "unknown"
AMBIGUOUS = "ambiguous"

VALID_STATES = frozenset({LOST, PRESENT, UNKNOWN, AMBIGUOUS})
#: states that are uninformative about block membership
WILDCARD_STATES = frozenset({UNKNOWN, AMBIGUOUS})


# --------------------------------------------------------------------------- #
# tree plumbing
# --------------------------------------------------------------------------- #

def _node(tree, nid):
    return tree["nodes"][nid]


def _children(tree, nid):
    return _node(tree, nid).get("children") or []


def _is_tip(tree, nid):
    return not _children(tree, nid)


def _postorder(tree):
    """Node ids, children before parents.  Iterative: no recursion limit."""
    root = tree["root"]
    order = []
    stack = [(root, False)]
    seen = set()
    while stack:
        nid, expanded = stack.pop()
        if expanded:
            order.append(nid)
            continue
        if nid in seen:
            raise ValueError(f"tree is not acyclic: node {nid} reached twice")
        seen.add(nid)
        stack.append((nid, True))
        for child in reversed(_children(tree, nid)):
            stack.append((child, False))
    return order


def _tip_name(tree, nid, names_by_id):
    name = names_by_id.get(nid)
    if name is None:
        name = _node(tree, nid).get("name")
    if name is None:
        raise ValueError(f"tip node {nid} has no name")
    return name


def _names_by_id(tree):
    return {nid: name for name, nid in tree["tips"].items()}


def _summarise(tree, states):
    """Post-order summary per node.

    Returns (order, info) where info[nid] is a dict with:
        "tips"      list[str]  descendant tip names (unsorted, discovery order)
        "n_lost"    int        descendant tips with state "lost"
        "n_present" int        descendant tips with state "present"
        "wildcards" list[str]  descendant tips that are unknown/ambiguous
    """
    names_by_id = _names_by_id(tree)
    order = _postorder(tree)
    info = {}
    for nid in order:
        kids = _children(tree, nid)
        if not kids:
            name = _tip_name(tree, nid, names_by_id)
            state = states.get(name, UNKNOWN)
            if state not in VALID_STATES:
                raise ValueError(
                    f"tip {name!r} has invalid state {state!r}; "
                    f"expected one of {sorted(VALID_STATES)}"
                )
            info[nid] = {
                "tips": [name],
                "n_lost": 1 if state == LOST else 0,
                "n_present": 1 if state == PRESENT else 0,
                "wildcards": [name] if state in WILDCARD_STATES else [],
            }
            continue
        tips = []
        wild = []
        n_lost = 0
        n_present = 0
        for child in kids:
            c = info[child]
            tips.extend(c["tips"])
            wild.extend(c["wildcards"])
            n_lost += c["n_lost"]
            n_present += c["n_present"]
        info[nid] = {
            "tips": tips,
            "n_lost": n_lost,
            "n_present": n_present,
            "wildcards": wild,
        }
    return order, info


def _all_lost(rec):
    """Every informative descendant tip is "lost", and there is at least one."""
    return rec["n_lost"] > 0 and rec["n_present"] == 0


def _lost_mrca(tree, nid, info):
    """Descend from `nid` to the MRCA of the "lost" tips at or below it."""
    target = info[nid]["n_lost"]
    cur = nid
    while True:
        nxt = None
        for child in _children(tree, cur):
            if info[child]["n_lost"] == target:
                nxt = child
                break
        if nxt is None:
            return cur
        cur = nxt


# --------------------------------------------------------------------------- #
# public API
# --------------------------------------------------------------------------- #

def assign_events(tree, states, *, hoist_through_wildcards=False):
    """Minimum set of irreversible loss events for one locus.

    Parameters
    ----------
    tree : dict
        Tree in the data-contract form described in the module docstring.
    states : dict[str, str]
        Tip name -> one of "lost" / "present" / "unknown" / "ambiguous".
        Tips absent from the mapping are treated as "unknown".
    hoist_through_wildcards : bool, keyword-only, default False
        Which end of the placement interval "node"/"branch" report.

        False (default, conservative): the MRCA of the lost tips in the block
        ("node_min").  No wildcard can move an event upward, so the event never
        claims that an unobserved genome carries the deletion.  This matters
        here because some low-coverage genomes are "unknown" at most loci; a
        hoisted event would silently assert a deletion that was never seen in
        them.

        True: the *maximal* all-lost node ("node_max") -- the deepest branch the
        loss could sit on once wildcards are absorbed.  Same event count; only
        the authoritative placement (and therefore "tips", "n_lost",
        "n_unknown", "wildcards", "is_terminal") changes.

    Returns
    -------
    list[dict]
        One Event per independent loss.  Keys:

        "node", "branch"       authoritative placement (node_min by default;
                               node_max when hoist_through_wildcards=True) and
                               its subtending branch (parent_id, node_id)
        "tips", "n_lost"       tip names below the authoritative node, sorted,
                               and how many of them are "lost"
        "n_unknown",           wildcard tips absorbed *inside* the
        "wildcards"            authoritative node's subtree
        "is_terminal"          True iff the authoritative node is a tip; it
                               always describes "node", i.e. node_min under the
                               default, never node_max
        "node_min"             conservative node: MRCA of the block's lost tips
        "node_max"             deepest ancestor still all-lost with wildcards
                               absorbed (what hoisting would choose); walking up
                               stops at the first ancestor with an informative
                               "present" tip
        "placement_certain"    node_min == node_max
        "wildcards_above"      sorted wildcard tips lying strictly between
                               node_min and node_max: the genomes whose unknown
                               state is *why* the placement is uncertain, as
                               opposed to "wildcards", which are unobserved
                               genomes already inside the block

        Sorted by (first tip name, node id) for determinism.  Empty list if no
        tip is "lost".

    Notes
    -----
    Root case: if every informative tip is "lost", the single event is reported
    on the root node itself, with ``"branch": (None, root_id)`` -- the root has
    no subtending branch, so the loss is only placeable "at or before the root".
    """
    root = tree["root"]
    _, info = _summarise(tree, states)
    if info[root]["n_lost"] == 0:
        return []  # nothing lost anywhere; wildcards alone buy no events

    events = []
    for nid, rec in info.items():
        if not _all_lost(rec):
            continue
        parent = _node(tree, nid).get("parent")
        if parent is not None and _all_lost(info[parent]):
            continue  # not maximal

        node_max = nid
        node_min = _lost_mrca(tree, nid, info)
        placed = node_max if hoist_through_wildcards else node_min
        prec = info[placed]
        # wildcards in the node_min..node_max interval, i.e. outside the
        # conservative block but swallowed by hoisting
        inside_min = set(info[node_min]["wildcards"])
        above = [w for w in info[node_max]["wildcards"] if w not in inside_min]
        events.append(
            {
                "node": placed,
                "branch": (_node(tree, placed).get("parent"), placed),
                "tips": sorted(prec["tips"]),
                "n_lost": prec["n_lost"],
                "n_unknown": len(prec["wildcards"]),
                "wildcards": sorted(prec["wildcards"]),
                "is_terminal": _is_tip(tree, placed),
                "node_min": node_min,
                "node_max": node_max,
                "placement_certain": node_min == node_max,
                "wildcards_above": sorted(above),
            }
        )

    events.sort(key=lambda e: (e["tips"][0], e["node"]))
    return events


def count_events(tree, states, *, hoist_through_wildcards=False):
    """Minimum number of independent loss events (convenience wrapper)."""
    return len(
        assign_events(
            tree, states, hoist_through_wildcards=hoist_through_wildcards
        )
    )


def is_monophyletic(tree, tip_names):
    """True if `tip_names` is exactly the tip set of some node of the tree.

    Duplicates are ignored.  A single tip is monophyletic (it is its own clade).
    An empty collection is not.  A name that is not a tip of this tree raises
    KeyError, since that is a caller bug rather than a biological answer.
    """
    target = set(tip_names)
    if not target:
        return False
    missing = target - set(tree["tips"])
    if missing:
        raise KeyError(f"not tips of this tree: {sorted(missing)}")

    _, info = _summarise(tree, {})
    n = len(target)
    for rec in info.values():
        tips = rec["tips"]
        if len(tips) == n and set(tips) == target:
            return True
    return False
