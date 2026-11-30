"""Newick parsing, rerooting and writing -- pure Python standard library.

Data contract
-------------
a node is a dict:
    "id":       int, unique; assigned in post-order
    "name":     str or None   (None for internal nodes)
    "parent":   int or None   (None for the root)
    "children": list[int]     (empty for tips)
    "bl":       float         branch length to parent; 0.0 for the root
    "support":  str or None   internal label as written, e.g. "100/100"

a tree is a dict:
    "nodes": dict[int, node]
    "root":  int
    "tips":  dict[str, int]   tip name -> node id

Design notes / documented choices
---------------------------------
* ``support`` is treated as a property of the *stem branch* of the node that
  carries it, exactly like ``bl``.  Newick stores both on the child node, and
  both describe the edge, not the node.  So when ``reroot`` flips the direction
  of an edge, the support label travels with the edge alongside the length.
* ``reroot`` splits the outgroup's stem branch evenly (L/2 each side).  Both
  halves inherit the original edge's support label (for an outgroup *tip* that
  label is always ``None``, since a tip's label is its name).
* When the old root is left with a single child after the flip, it is
  suppressed and its branch length is added to the surviving child's.  If both
  merged edges carried a support label, the first non-``None`` one survives
  (they describe the same bipartition).  If the merged edge is terminal in the
  rerooted tree, the label is dropped, because a tip's Newick label is its
  name.  The old root's own label, if the input had one, is also dropped: a
  root label describes no edge.
* Branch lengths are written with the shortest decimal form that round-trips
  exactly, so parse -> write -> parse reproduces float values bit for bit.
* An unquoted underscore is kept as a literal underscore (it is *not* turned
  into a space as strict Newick would have it): real tip names here are
  ``_2001_1111``, ``Country_zoo__3333`` and the like.
* Node ids are always a contiguous ``0..n-1`` range in post-order.
"""

from __future__ import annotations

import math as _math

__all__ = [
    "parse_newick",
    "reroot",
    "tips_of",
    "postorder",
    "preorder",
    "is_rooted",
    "total_length",
    "write_newick",
]

_PUNCT = "(),:;"
_NEEDS_QUOTE = set("()[]':;,\t\n\r ")


# ---------------------------------------------------------------- tokenizing


def _tokenize(text):
    """Return a list of (kind, value) with kind in {"punct", "label"}.

    Square-bracket comments are stripped.  Single-quoted labels are returned
    verbatim (with doubled '' collapsed to a literal quote) and are always
    reported as labels even if they look like punctuation.
    """
    tokens = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch in " \t\r\n":
            i += 1
        elif ch == "[":
            depth = 1
            i += 1
            while i < n and depth:
                if text[i] == "[":
                    depth += 1
                elif text[i] == "]":
                    depth -= 1
                i += 1
            if depth:
                raise ValueError("unterminated comment: '[' without ']'")
        elif ch == "]":
            raise ValueError("unbalanced comment bracket: ']' without '['")
        elif ch == "'":
            i += 1
            buf = []
            while True:
                if i >= n:
                    raise ValueError("unterminated quoted name (missing closing ')")
                if text[i] == "'":
                    if i + 1 < n and text[i + 1] == "'":
                        buf.append("'")
                        i += 2
                        continue
                    i += 1
                    break
                buf.append(text[i])
                i += 1
            tokens.append(("label", "".join(buf)))
        elif ch in _PUNCT:
            tokens.append(("punct", ch))
            i += 1
        else:
            start = i
            while i < n and text[i] not in _PUNCT and text[i] not in " \t\r\n[]'":
                i += 1
            tokens.append(("label", text[start:i]))
    return tokens


# ------------------------------------------------------------------ parsing


def _read_label_and_length(tokens, i):
    """Read an optional label then an optional ':' length starting at i."""
    label = None
    if i < len(tokens) and tokens[i][0] == "label":
        label = tokens[i][1]
        i += 1
    bl = 0.0
    if i < len(tokens) and tokens[i] == ("punct", ":"):
        i += 1
        if i >= len(tokens) or tokens[i][0] != "label":
            raise ValueError("expected a branch length after ':'")
        raw = tokens[i][1]
        try:
            bl = float(raw)
        except ValueError:
            raise ValueError(f"branch length is not a number: {raw!r}") from None
        i += 1
    return label, bl, i


def parse_newick(text):
    """Parse a Newick string into a tree dict (see module docstring)."""
    if not isinstance(text, str):
        raise ValueError("parse_newick() needs a string")
    tokens = _tokenize(text)
    if not tokens or all(t == ("punct", ";") for t in tokens):
        raise ValueError("empty tree: no nodes found in the Newick string")

    nodes = {}

    def new_node(name, support, children, bl):
        nid = len(nodes)
        nodes[nid] = {
            "id": nid,
            "name": name,
            "parent": None,
            "children": list(children),
            "bl": float(bl),
            "support": support,
        }
        for c in children:
            nodes[c]["parent"] = nid
        return nid

    stack = []  # stack of child-id lists, one per open '('
    root = None

    def attach(nid):
        nonlocal root
        if stack:
            stack[-1].append(nid)
        elif root is None:
            root = nid
        else:
            raise ValueError(
                "more than one tree (or trailing garbage) in the Newick string"
            )

    i = 0
    ntok = len(tokens)
    while i < ntok:
        tok = tokens[i]
        if tok == ("punct", "("):
            stack.append([])
            i += 1
        elif tok == ("punct", ","):
            if not stack:
                raise ValueError("',' outside of any parenthesised group")
            i += 1
        elif tok == ("punct", ")"):
            if not stack:
                raise ValueError("unbalanced parentheses: ')' without a matching '('")
            kids = stack.pop()
            if not kids:
                raise ValueError("empty parenthesised group '()'")
            i += 1
            label, bl, i = _read_label_and_length(tokens, i)
            attach(new_node(None, label, kids, bl))
        elif tok == ("punct", ";"):
            i += 1
            break
        elif tok == ("punct", ":"):
            # a length with no preceding label: an unnamed tip
            label, bl, i = _read_label_and_length(tokens, i)
            attach(new_node(label, None, [], bl))
        else:  # a label: a tip
            label, bl, i = _read_label_and_length(tokens, i)
            attach(new_node(label, None, [], bl))

    if stack:
        raise ValueError(
            f"unbalanced parentheses: {len(stack)} '(' left unclosed"
        )
    if root is None:
        raise ValueError("empty tree: no nodes found in the Newick string")
    while i < ntok:
        if tokens[i] != ("punct", ";"):
            raise ValueError(f"trailing content after ';': {tokens[i][1]!r}")
        i += 1

    nodes[root]["bl"] = 0.0
    nodes[root]["parent"] = None

    tips = {}
    for nid, nd in nodes.items():
        if nd["children"]:
            continue
        name = nd["name"]
        if name is None:
            continue
        if name in tips:
            raise ValueError(f"duplicate tip name: {name!r}")
        tips[name] = nid

    tree = {"nodes": nodes, "root": root, "tips": tips}
    return _renumber_postorder(tree)


# ------------------------------------------------------- traversal helpers


def preorder(tree):
    """Node ids, parents before children, children left to right."""
    nodes = tree["nodes"]
    out = []
    stack = [tree["root"]]
    while stack:
        nid = stack.pop()
        out.append(nid)
        stack.extend(reversed(nodes[nid]["children"]))
    return out


def postorder(tree):
    """Node ids, children before parents, children left to right."""
    nodes = tree["nodes"]
    out = []
    stack = [(tree["root"], False)]
    while stack:
        nid, expanded = stack.pop()
        if expanded:
            out.append(nid)
            continue
        stack.append((nid, True))
        for c in reversed(nodes[nid]["children"]):
            stack.append((c, False))
    return out


def tips_of(tree, node_id):
    """The set of tip names at or below node_id."""
    nodes = tree["nodes"]
    if node_id not in nodes:
        raise ValueError(f"no such node id: {node_id!r}")
    names = set()
    stack = [node_id]
    while stack:
        nd = nodes[stack.pop()]
        if nd["children"]:
            stack.extend(nd["children"])
        elif nd["name"] is not None:
            names.add(nd["name"])
    return names


def is_rooted(tree):
    """True when the root has exactly two children."""
    return len(tree["nodes"][tree["root"]]["children"]) == 2


def total_length(tree, node_id=None):
    """Summed branch lengths below node_id, excluding its own stem branch."""
    nodes = tree["nodes"]
    if node_id is None:
        node_id = tree["root"]
    if node_id not in nodes:
        raise ValueError(f"no such node id: {node_id!r}")
    total = 0.0
    stack = list(nodes[node_id]["children"])
    while stack:
        nid = stack.pop()
        total += nodes[nid]["bl"]
        stack.extend(nodes[nid]["children"])
    return total


# ---------------------------------------------------------------- renumber


def _renumber_postorder(tree):
    """Return an equivalent tree whose ids are 0..n-1 in post-order."""
    nodes = tree["nodes"]
    order = postorder(tree)
    if len(order) != len(nodes):
        raise ValueError("tree is not connected: unreachable nodes present")
    remap = {old: new for new, old in enumerate(order)}
    new_nodes = {}
    for old in order:
        nd = nodes[old]
        new = remap[old]
        new_nodes[new] = {
            "id": new,
            "name": nd["name"],
            "parent": None if nd["parent"] is None else remap[nd["parent"]],
            "children": [remap[c] for c in nd["children"]],
            "bl": float(nd["bl"]),
            "support": nd["support"],
        }
    new_root = remap[tree["root"]]
    new_nodes[new_root]["parent"] = None
    new_nodes[new_root]["bl"] = 0.0
    tips = {}
    for nid, nd in new_nodes.items():
        if not nd["children"] and nd["name"] is not None:
            if nd["name"] in tips:
                raise ValueError(f"duplicate tip name: {nd['name']!r}")
            tips[nd["name"]] = nid
    return {"nodes": new_nodes, "root": new_root, "tips": tips}


# ---------------------------------------------------------------- rerooting


def reroot(tree, outgroup_name):
    """Re-root on the midpoint of the branch leading to tip ``outgroup_name``.

    Returns a new tree; the input is left untouched.  See the module docstring
    for the documented handling of branch lengths, support labels and the
    suppression of a degree-two old root.
    """
    nodes = tree["nodes"]
    if outgroup_name not in tree["tips"]:
        raise ValueError(f"outgroup is not a tip of this tree: {outgroup_name!r}")
    tip = tree["tips"][outgroup_name]
    if nodes[tip]["children"]:
        raise ValueError(f"outgroup {outgroup_name!r} is not a tip")
    if nodes[tip]["parent"] is None:
        raise ValueError(
            f"outgroup {outgroup_name!r} is the root of a single-node tree; "
            "there is no branch to re-root on"
        )

    # --- undirected view: adjacency plus one (length, support) per edge
    adj = {nid: [] for nid in nodes}
    edges = {}

    def ekey(a, b):
        return (a, b) if a < b else (b, a)

    for nid, nd in nodes.items():
        p = nd["parent"]
        if p is None:
            continue
        adj[p].append(nid)
        adj[nid].append(p)
        edges[ekey(nid, p)] = [float(nd["bl"]), nd["support"]]

    old_root = tree["root"]
    parent = nodes[tip]["parent"]
    length, support = edges.pop(ekey(tip, parent))

    # --- insert the new root in the middle of the outgroup's stem
    new_root = max(nodes) + 1
    adj[new_root] = []
    adj[tip].remove(parent)
    adj[parent].remove(tip)
    half = length / 2.0
    adj[new_root].append(tip)
    adj[tip].append(new_root)
    edges[ekey(new_root, tip)] = [half, support]
    adj[new_root].append(parent)
    adj[parent].append(new_root)
    edges[ekey(new_root, parent)] = [length - half, support]

    # --- suppress the old root if the flip left it with degree two
    if old_root != new_root and len(adj[old_root]) == 2:
        a, b = adj[old_root]
        la, sa = edges.pop(ekey(old_root, a))
        lb, sb = edges.pop(ekey(old_root, b))
        adj[a].remove(old_root)
        adj[b].remove(old_root)
        del adj[old_root]
        if b not in adj[a]:
            adj[a].append(b)
            adj[b].append(a)
            edges[ekey(a, b)] = [la + lb, sa if sa is not None else sb]

    # --- re-orient from the new root
    children = {}
    par = {new_root: None}
    stack = [new_root]
    seen = set()
    while stack:
        nid = stack.pop()
        if nid in seen:
            raise ValueError("cycle detected while rerooting; input is not a tree")
        seen.add(nid)
        kids = [m for m in adj[nid] if m != par[nid]]
        children[nid] = kids
        for m in kids:
            par[m] = nid
        stack.extend(reversed(kids))

    out_nodes = {}
    for nid in seen:
        src = nodes.get(nid)
        p = par[nid]
        if p is None:
            bl, sup = 0.0, None
        else:
            bl, sup = edges[ekey(nid, p)]
        out_nodes[nid] = {
            "id": nid,
            "name": None if src is None else src["name"],
            "parent": p,
            "children": children[nid],
            "bl": float(bl),
            # a tip's Newick label is its name, so a tip never carries a
            # support label even if a merged edge brought one with it
            "support": sup if children[nid] else None,
        }
    tips = {
        nd["name"]: nid
        for nid, nd in out_nodes.items()
        if not nd["children"] and nd["name"] is not None
    }
    return _renumber_postorder({"nodes": out_nodes, "root": new_root, "tips": tips})


# ------------------------------------------------------------------ writing


def _fmt_length(x):
    """Shortest decimal form of x that parses back to exactly x."""
    x = float(x)
    if not _math.isfinite(x):
        raise ValueError(f"branch length is not finite: {x!r}")
    if x == int(x):
        s = str(int(x))
        if float(s) == x:
            return s
    s = repr(x)
    if "e" in s or "E" in s:
        for prec in range(6, 18):
            cand = f"{x:.{prec}f}"
            if float(cand) == x:
                return cand
    return s


def _quote(name):
    if name == "" or any(c in _NEEDS_QUOTE for c in name):
        return "'" + name.replace("'", "''") + "'"
    return name


def write_newick(tree):
    """Serialise a tree back to a Newick string (round-trips with parse)."""
    nodes = tree["nodes"]
    pieces = {}
    for nid in postorder(tree):
        nd = nodes[nid]
        if nd["children"]:
            body = "(" + ",".join(pieces.pop(c) for c in nd["children"]) + ")"
            if nd["support"] is not None:
                body += _quote(nd["support"])
        else:
            body = "" if nd["name"] is None else _quote(nd["name"])
        if nd["parent"] is not None:
            body += ":" + _fmt_length(nd["bl"])
        pieces[nid] = body
    return pieces[tree["root"]] + ";"
