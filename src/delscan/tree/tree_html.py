"""Render a rooted tree with deletion losses on its branches as a self-contained HTML page.

Implements `delscan tree`. No external libraries: the page embeds its own topology
and event data as JSON and draws the tree itself, so it works offline and survives
being emailed around.

    delscan tree <tree.newick> <outgroup> <events.tsv> <out.html>
                 [--gff genes.gff] [--lineages lineages.tsv]
                 [--tiers confirmed,provisional] [--title "..."]

Layout is done in the browser rather than here, because collapsing a clade has to
re-flow the tree to be of any use on a tree with hundreds of tips, and that means the layout has to be
recomputed as the user works.
"""
from __future__ import annotations

import csv
import json
import os
import sys

from . import newick


# --------------------------------------------------------------------------
# inputs

def read_genes(path):
    """[(start0, end, label, product)] from a Mycobrowser GFF."""
    if not path:
        return []
    keep = {"CDS", "gene", "tRNA", "rRNA", "ncRNA", "misc_RNA"}
    out, seen = [], set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in keep:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            locus = attrs.get("Locus") or attrs.get("locus_tag") or ""
            nm = attrs.get("Name") or locus
            label = locus if nm == locus else "%s(%s)" % (nm, locus)
            key = (int(f[3]), int(f[4]), label)
            if key in seen:
                continue
            seen.add(key)
            out.append((int(f[3]) - 1, int(f[4]), label, attrs.get("Product", "")))
    out.sort()
    return out


def genes_in(genes, start, end):
    hits = []
    for gs, ge, label, product in genes:
        if ge <= start or gs >= end:
            continue
        frac = (min(end, ge) - max(start, gs)) / float(ge - gs)
        hits.append({"g": label, "f": round(frac, 2), "p": product[:90]})
    return hits


def read_lineages(path):
    if not path:
        return {}
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row["sample"]] = row.get("lineage", "")
    return out


# --------------------------------------------------------------------------
# build the payload

def build(tree_path, outgroup, events_path, gff=None, lineages=None,
          tiers=("confirmed", "provisional")):
    tree = newick.reroot(newick.parse_newick(open(tree_path).read()), outgroup)
    nodes = tree["nodes"]
    genes = read_genes(gff)
    lin = read_lineages(lineages)

    # events, filtered by tier
    kept, skipped = [], 0
    loci = {}
    with open(events_path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["tier"] not in tiers:
                skipped += 1
                continue
            rid = row["region_id"]
            if rid not in loci:
                s, e = int(row["start"]), int(row["end"])
                loci[rid] = {
                    "id": rid,
                    "label": rid.split("|")[1] if "|" in rid else rid,
                    "s": s, "e": e, "len": int(row["length"]),
                    "tier": row["tier"],
                    "sharp": row["sharpness"],
                    "empty": int(row["n_empty"]),
                    "dep": int(row["n_depleted"]),
                    "masked": float(row["masked_frac"]),
                    "reasons": row["tier_reasons"],
                    "nev": int(row["n_events"]),
                    "namb": int(row.get("n_ambiguous") or 0),
                    "nnpw": int(row.get("n_nopower") or 0),
                    "amb": (row.get("ambiguous_tips") or "").split(";") if row.get("ambiguous_tips") else [],
                    "npw": (row.get("nopower_tips") or "").split(";") if row.get("nopower_tips") else [],
                    "genes": genes_in(genes, s, e),
                }
            kept.append({
                "r": rid,
                "n": int(row["node"]),
                "lost": int(row["n_lost"]),
                "below": int(row["n_tips_below"]),
                "term": int(row["is_terminal"]),
                "cert": int(row["placement_certain"]),
                "nmax": int(row["node_max"]),
                "wabove": int(row["n_wildcards_above"]),
                "car": row["carriers"].split(";") if row["carriers"] else [],
            })

    # slim topology: parent, name, bl, support
    out_nodes = []
    for nid in sorted(nodes):
        nd = nodes[nid]
        out_nodes.append({
            "i": nid,
            "p": nd["parent"] if nd["parent"] is not None else -1,
            "nm": nd["name"] or "",
            "bl": round(nd["bl"], 10),
            "sup": nd["support"] or "",
        })

    tipmeta = {}
    for name in tree["tips"]:
        sample = name if name in lin else name.replace("_", "")
        tipmeta[name] = lin.get(sample, "")

    return {
        "nodes": out_nodes,
        "root": tree["root"],
        "events": kept,
        "loci": list(loci.values()),
        "tipmeta": tipmeta,
        "meta": {
            "tree": os.path.basename(tree_path),
            "outgroup": outgroup,
            "n_tips": len(tree["tips"]),
            "n_loci": len(loci),
            "n_events": len(kept),
            "skipped_rows": skipped,
            "tiers": list(tiers),
        },
    }


# --------------------------------------------------------------------------
# page

PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root{
  --bg:#fbfaf8; --panel:#ffffff; --ink:#1b1a18; --muted:#6b6660; --line:#e2ddd6;
  --accent:#2f6f6b; --confirmed:#1f7a5c; --provisional:#b07d2a; --rejected:#9a9a9a;
  --hl:#d94f30; --shadow:0 1px 3px rgba(0,0,0,.08),0 8px 24px rgba(0,0,0,.06);
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --bg:#14171a; --panel:#1b1f23; --ink:#e8e6e3; --muted:#9aa0a6; --line:#2b3136;
  --accent:#6fd3c7; --confirmed:#54c79a; --provisional:#e0ab57; --rejected:#6f7276;
  --hl:#ff7a5c; --shadow:0 1px 3px rgba(0,0,0,.4),0 8px 24px rgba(0,0,0,.3);
}}
:root[data-theme="dark"]{
  --bg:#14171a; --panel:#1b1f23; --ink:#e8e6e3; --muted:#9aa0a6; --line:#2b3136;
  --accent:#6fd3c7; --confirmed:#54c79a; --provisional:#e0ab57; --rejected:#6f7276;
  --hl:#ff7a5c; --shadow:0 1px 3px rgba(0,0,0,.4),0 8px 24px rgba(0,0,0,.3);
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
 font:14px/1.5 ui-sans-serif,system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
header{position:sticky;top:0;z-index:10;background:var(--panel);border-bottom:1px solid var(--line);
 padding:10px 16px;display:flex;flex-wrap:wrap;gap:12px;align-items:center;box-shadow:var(--shadow)}
h1{font-size:15px;margin:0 12px 0 0;font-weight:650;letter-spacing:-.01em}
.sub{color:var(--muted);font-size:12px}
.ctl{display:flex;gap:6px;align-items:center;font-size:12px;color:var(--muted)}
.ctl select,.ctl input[type=search],.ctl input[type=number]{font:inherit;font-size:12px;color:var(--ink);
 background:var(--bg);border:1px solid var(--line);border-radius:6px;padding:3px 6px}
.ctl input[type=search]{width:150px}
.ctl input[type=number]{width:62px}
button{font:inherit;font-size:12px;color:var(--ink);background:var(--bg);border:1px solid var(--line);
 border-radius:6px;padding:4px 9px;cursor:pointer}
button:hover{border-color:var(--accent)}
button.on{background:var(--accent);color:#fff;border-color:var(--accent)}
main{display:flex;align-items:flex-start;gap:0}
#treewrap{flex:1 1 auto;overflow:auto;max-height:calc(100vh - 56px);padding:8px 0 40px 8px}
aside{flex:0 0 360px;max-height:calc(100vh - 56px);overflow:auto;background:var(--panel);
 border-left:1px solid var(--line);padding:14px 16px 40px}
aside h2{font-size:13px;text-transform:uppercase;letter-spacing:.06em;color:var(--muted);margin:0 0 8px}
.locus{border:1px solid var(--line);border-radius:8px;padding:9px 10px;margin-bottom:8px;cursor:pointer;background:var(--bg)}
.locus:hover{border-color:var(--accent)}
.locus.sel{border-color:var(--hl);box-shadow:0 0 0 1px var(--hl) inset}
.locus .nm{font-weight:650}
.locus .co{color:var(--muted);font-size:12px;font-variant-numeric:tabular-nums}
.pill{display:inline-block;font-size:10px;text-transform:uppercase;letter-spacing:.05em;
 padding:1px 6px;border-radius:99px;color:#fff;vertical-align:1px}
.pill.confirmed{background:var(--confirmed)} .pill.provisional{background:var(--provisional)}
.pill.rejected{background:var(--rejected)}
dl{margin:8px 0 0;display:grid;grid-template-columns:auto 1fr;gap:2px 10px;font-size:12px}
dt{color:var(--muted)} dd{margin:0;font-variant-numeric:tabular-nums}
.genes{font-size:12px;margin-top:6px}
.genes code{background:var(--bg);border:1px solid var(--line);border-radius:4px;padding:0 4px}
.warn{color:var(--provisional)}
svg{display:block;font:11px ui-monospace,SFMono-Regular,Menlo,monospace}
.branch{stroke:var(--line);stroke-width:1.2;fill:none}
.branch.hl{stroke:var(--hl);stroke-width:2.4}
.tip{fill:var(--muted)}
.tip.carrier{fill:var(--hl);font-weight:700}
.tip.borderline{fill:var(--provisional);font-style:italic}
.tip.nopower{fill:var(--rejected);font-style:italic;opacity:.75}
.tri{fill:var(--line);stroke:var(--muted);stroke-width:.7;cursor:pointer}
.tri:hover{fill:var(--muted)}
.ev{cursor:pointer;stroke:var(--panel);stroke-width:1}
.ev:hover{stroke:var(--ink)}
.evlabel{fill:var(--ink);font-size:9px;pointer-events:none}
.nodehit{fill:transparent;cursor:pointer}
.empty{color:var(--muted);font-size:12px;padding:10px 0}
footer{padding:10px 16px;color:var(--muted);font-size:11px;border-top:1px solid var(--line)}
@media (max-width:900px){main{flex-direction:column}aside{flex:1 1 auto;width:100%;border-left:0;
 border-top:1px solid var(--line);max-height:none}#treewrap{max-height:60vh;width:100%}}
</style>
</head>
<body>
<header>
  <h1>__TITLE__</h1>
  <span class="sub" id="hdrstat"></span>
  <span class="ctl">tier
    <select id="tier"><option value="confirmed">confirmed only</option>
    <option value="both" selected>confirmed + provisional</option></select></span>
  <span class="ctl">max events/locus <input type="number" id="maxev" value="5" min="1" max="200"></span>
  <span class="ctl">min bp <input type="number" id="minbp" value="0" min="0" step="50"></span>
  <span class="ctl"><label><input type="checkbox" id="genesonly"> gene overlap only</label></span>
  <span class="ctl"><label><input type="checkbox" id="certonly"> certain placement only</label></span>
  <span class="ctl"><label><input type="checkbox" id="showroot"> show tree-wide losses</label></span>
  <span class="ctl">search <input type="search" id="q" placeholder="gene, locus, tip"></span>
  <button id="collapse" class="on">collapse uninformative</button>
  <button id="expandall">expand all</button>
  <span class="ctl">x-axis
    <select id="xmode"><option value="clad" selected>cladogram</option>
    <option value="bl">branch length</option></select></span>
</header>
<main>
  <div id="treewrap"><svg id="svg"></svg></div>
  <aside>
    <h2 id="panelhead">Loci</h2>
    <div id="panel"></div>
  </aside>
</main>
<footer id="foot"></footer>
<script id="data" type="application/json">__DATA__</script>
<script>
const D = JSON.parse(document.getElementById('data').textContent);
const N = {}; D.nodes.forEach(n => { N[n.i] = n; n.kids = []; });
D.nodes.forEach(n => { if (n.p >= 0) N[n.p].kids.push(n.i); });
const LOCI = {}; D.loci.forEach(l => LOCI[l.id] = l);
const TIPS = D.nodes.filter(n => n.kids.length === 0);

// ladderise: smaller subtrees first, so the picture is readable
const nTips = {};
(function count(i){ const n = N[i];
  nTips[i] = n.kids.length ? n.kids.reduce((a,k)=>a+count(k),0) : 1; return nTips[i]; })(D.root);
D.nodes.forEach(n => n.kids.sort((a,b) => nTips[a]-nTips[b] || a-b));

const depth = {}; (function dep(i,d){ depth[i]=d; N[i].kids.forEach(k=>dep(k,d+1)); })(D.root,0);
const cum = {}; (function cu(i,x){ cum[i]=x; N[i].kids.forEach(k=>cu(k,x+N[k].bl)); })(D.root,0);
const maxDepth = Math.max(...Object.values(depth));
const maxCum = Math.max(...Object.values(cum));

const state = { collapsed:new Set(), sel:null, selNode:null };
const nRoot = D.events.filter(e => e.n === D.root).length;
const el = id => document.getElementById(id);

function activeEvents(){
  const tier = el('tier').value, maxev = +el('maxev').value, minbp = +el('minbp').value;
  const genesonly = el('genesonly').checked, certonly = el('certonly').checked;
  const showroot = el('showroot').checked;
  const q = el('q').value.trim().toLowerCase();
  return D.events.filter(e => {
    const L = LOCI[e.r];
    // A loss placed at the root is lost in every genome on the tree, so it marks no
    // branch and cannot be told apart from reference sequence nothing maps to
    // (duplicated genes, transposases, 13E12 repeats -- all invisible behind the
    // MAPQ>=30 prefilter). Off by default, and never a phylogenetic result.
    if (e.n === D.root && !showroot) return false;
    if (tier === 'confirmed' && L.tier !== 'confirmed') return false;
    if (L.nev > maxev) return false;
    if (L.len < minbp) return false;
    if (genesonly && !L.genes.length) return false;
    if (certonly && !e.cert) return false;
    if (q){
      const hay = (L.label + ' ' + L.id + ' ' + L.genes.map(g=>g.g).join(' ') + ' '
                   + e.car.join(' ')).toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });
}

function autoCollapse(byNode){
  // collapse every maximal subtree that carries no visible event
  state.collapsed.clear();
  const has = {};
  (function walk(i){ let h = byNode.has(i);
    N[i].kids.forEach(k => { if (walk(k)) h = true; }); has[i] = h; return h; })(D.root);
  (function walk(i){ const n = N[i]; if (!n.kids.length) return;
    if (!has[i]) { state.collapsed.add(i); return; } n.kids.forEach(walk); })(D.root);
}

function layout(){
  // y for every visible node; a collapsed node behaves as one leaf
  const y = {}; let row = 0; const visible = [];
  (function walk(i){
    const n = N[i]; visible.push(i);
    if (!n.kids.length || state.collapsed.has(i)) { y[i] = row++; return; }
    const ys = n.kids.map(k => { walk(k); return y[k]; });
    y[i] = (Math.min(...ys) + Math.max(...ys)) / 2;
  })(D.root);
  return { y, visible, rows: row };
}

function render(){
  const evs = activeEvents();
  const byNode = new Map();
  evs.forEach(e => { if (!byNode.has(e.n)) byNode.set(e.n, []); byNode.get(e.n).push(e); });
  if (el('collapse').classList.contains('on')) autoCollapse(byNode);
  const { y, visible, rows } = layout();

  const xmode = el('xmode').value;
  const ROW = 15, PADL = 10, PADT = 14, LBL = 230;
  const width = Math.max(760, (document.getElementById('treewrap').clientWidth || 900) - LBL - 40);
  const xOf = i => PADL + (xmode === 'bl' ? (cum[i]/maxCum) : (depth[i]/maxDepth)) * width;
  const yOf = i => PADT + y[i]*ROW;
  const H = PADT*2 + rows*ROW, W = PADL + width + LBL;
  const svg = el('svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('width', W); svg.setAttribute('height', H);

  const hlNodes = new Set();
  if (state.sel) D.events.filter(e => e.r === state.sel).forEach(e => hlNodes.add(e.n));
  const carriers = new Set();
  if (state.sel) D.events.filter(e => e.r === state.sel).forEach(e => e.car.forEach(c => carriers.add(c)));
  const borderline = new Set(state.sel ? (LOCI[state.sel].amb || []) : []);
  const nopower = new Set(state.sel ? (LOCI[state.sel].npw || []) : []);

  let s = '';
  // branches
  for (const i of visible){
    const n = N[i];
    if (n.p >= 0){
      const cls = hlNodes.has(i) ? 'branch hl' : 'branch';
      s += `<path class="${cls}" d="M${xOf(n.p).toFixed(1)} ${yOf(i).toFixed(1)} H${xOf(i).toFixed(1)}"/>`;
    }
    if (n.kids.length && !state.collapsed.has(i)){
      const ys = n.kids.map(yOf);
      s += `<path class="branch" d="M${xOf(i).toFixed(1)} ${Math.min(...ys).toFixed(1)} V${Math.max(...ys).toFixed(1)}"/>`;
    }
  }
  // collapsed triangles and tip labels
  for (const i of visible){
    const n = N[i];
    if (state.collapsed.has(i)){
      const x = xOf(i), yy = yOf(i), h = 5;
      s += `<polygon class="tri" data-node="${i}" points="${x},${yy} ${x+22},${yy-h} ${x+22},${yy+h}"/>`
         + `<text class="tip" x="${x+27}" y="${yy+3.5}">${nTips[i]} tips</text>`;
    } else if (!n.kids.length){
      const cls = carriers.has(n.nm) ? 'tip carrier'
                : borderline.has(n.nm) ? 'tip borderline'
                : nopower.has(n.nm) ? 'tip nopower' : 'tip';
      const linLbl = D.tipmeta[n.nm] ? ` · ${D.tipmeta[n.nm]}` : '';
      s += `<text class="${cls}" x="${(xOf(i)+5).toFixed(1)}" y="${(yOf(i)+3.5).toFixed(1)}">${esc(n.nm)}${esc(linLbl)}</text>`;
    }
  }
  // Event markers, one badge per visible branch. A branch hidden inside a collapsed
  // clade must roll its events up to the collapsed ancestor rather than vanish --
  // otherwise collapsing silently hides findings, which is worse than clutter.
  const vis = new Set(visible);
  const agg = new Map();
  for (const [nid, list] of byNode){
    let a = nid;
    while (a >= 0 && !vis.has(a)) a = N[a].p;
    if (a < 0) continue;
    if (!agg.has(a)) agg.set(a, []);
    agg.get(a).push(...list);
  }
  for (const [nid, list] of agg){
    const n = N[nid];
    const x = n.p >= 0 ? (xOf(n.p) + xOf(nid)) / 2 : Math.max(2, xOf(nid) - 8);
    const yy = yOf(nid);
    const best = list.some(e => LOCI[e.r].tier === 'confirmed') ? 'confirmed' : 'provisional';
    const r = Math.min(9, 3.2 + Math.log2(list.length + 1) * 1.7);
    const col = best === 'confirmed' ? 'var(--confirmed)' : 'var(--provisional)';
    const rolled = state.collapsed.has(nid) ? ' (rolled up)' : '';
    s += `<circle class="ev" data-node="${nid}" cx="${x.toFixed(1)}" cy="${yy.toFixed(1)}" r="${r.toFixed(1)}" fill="${col}"><title>${list.length} loss(es)${rolled}</title></circle>`;
    if (list.length > 1)
      s += `<text class="evlabel" x="${x.toFixed(1)}" y="${(yy+3).toFixed(1)}" text-anchor="middle">${list.length}</text>`;
  }
  svg.innerHTML = s;
  state.agg = agg;

  svg.querySelectorAll('.tri').forEach(t => t.onclick = () => {
    state.collapsed.delete(+t.dataset.node); el('collapse').classList.remove('on'); render(); });
  svg.querySelectorAll('.ev').forEach(c => c.onclick = () => {
    state.selNode = +c.dataset.node; showBranch(state.selNode, agg.get(state.selNode) || []); });

  const loci = new Set(evs.map(e => e.r));
  el('hdrstat').textContent =
    `${D.meta.n_tips} tips · ${loci.size} of ${D.meta.n_loci} loci shown · `
    + `${evs.length} events on ${byNode.size} branches, drawn at ${agg.size} marker(s) · `
    + `${state.collapsed.size} clades collapsed`;
  el('foot').textContent =
    `${D.meta.tree} rooted on ${D.meta.outgroup}. Tiers embedded: ${D.meta.tiers.join(', ')}; `
    + `${D.meta.skipped_rows} event rows of other tiers were not embedded. `
    + `${nRoot} embedded loss(es) sit at the root, i.e. absent from all ${D.meta.n_tips} genomes: `
    + `those mark no branch and are almost always reference sequence nothing maps to, so they are `
    + `hidden unless "show tree-wide losses" is ticked. `
    + `Marker size scales with the number of loci lost on that branch, not with deletion size.`;
  if (!state.selNode) listLoci(evs);
}

function esc(t){ return String(t).replace(/[&<>]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;'}[c])); }

function locusCard(L, e){
  const g = L.genes.length
    ? L.genes.map(x => `<code>${esc(x.g)}</code> ${(x.f*100).toFixed(0)}%`).join(', ')
    : '<span class="warn">no annotated gene</span>';
  const cert = e && !e.cert
    ? `<dt>placement</dt><dd class="warn">uncertain — could be ${e.wabove} wildcard tip(s) deeper</dd>` : '';
  const carr = e ? `<dt>carriers</dt><dd>${e.lost} of ${e.below} tips below${e.term ? ' (terminal branch)' : ''}</dd>` : '';
  const bord = (L.namb || L.nnpw)
    ? `<dt>not called</dt><dd class="warn">${L.namb} partly depleted, ${L.nnpw} without power`
      + ` &mdash; these look empty in a browser but are not called lost</dd>` : '';
  return `<div class="locus ${state.sel===L.id?'sel':''}" data-r="${esc(L.id)}">
    <div><span class="nm">${esc(L.label)}</span> <span class="pill ${L.tier}">${L.tier}</span></div>
    <div class="co">${L.s.toLocaleString()}–${L.e.toLocaleString()} · ${L.len.toLocaleString()} bp · ${L.nev} event${L.nev>1?'s':''} on the tree</div>
    <div class="genes">${g}</div>
    <dl>${carr}${bord}${cert}
      <dt>sharpness</dt><dd>${esc(L.sharp)} (${L.empty} empty / ${L.dep} depleted)</dd>
      ${L.masked>0?`<dt>masked</dt><dd>${(L.masked*100).toFixed(0)}%</dd>`:''}
      ${L.reasons?`<dt>flags</dt><dd class="warn">${esc(L.reasons)}</dd>`:''}
    </dl></div>`;
}

function listLoci(evs){
  const seen = new Map();
  evs.forEach(e => { if (!seen.has(e.r)) seen.set(e.r, e); });
  const items = [...seen.entries()].sort((a,b) =>
    (LOCI[a[0]].tier === LOCI[b[0]].tier ? 0 : LOCI[a[0]].tier === 'confirmed' ? -1 : 1)
    || LOCI[a[0]].nev - LOCI[b[0]].nev || LOCI[b[0]].len - LOCI[a[0]].len);
  el('panelhead').textContent = `Loci (${items.length})`;
  el('panel').innerHTML = items.length
    ? items.map(([rid, e]) => locusCard(LOCI[rid], e)).join('')
    : '<div class="empty">Nothing matches these filters.</div>';
  bindCards();
}

function showBranch(nid, list){
  const n = N[nid];
  el('panelhead').textContent = `Branch to node ${nid}`;
  const head = `<dl><dt>support</dt><dd>${esc(n.sup || '—')}</dd>
    <dt>branch length</dt><dd>${n.bl}</dd>
    <dt>tips below</dt><dd>${nTips[nid]}</dd>
    <dt>losses here</dt><dd>${list.length}</dd></dl>
    <p><button id="back">&larr; all loci</button></p>`;
  el('panel').innerHTML = head + list
    .slice().sort((a,b) => LOCI[b.r].len - LOCI[a.r].len)
    .map(e => locusCard(LOCI[e.r], e)).join('');
  el('back').onclick = () => { state.selNode = null; state.sel = null; render(); };
  bindCards();
}

function bindCards(){
  document.querySelectorAll('.locus').forEach(c => c.onclick = () => {
    state.sel = state.sel === c.dataset.r ? null : c.dataset.r; render();
    if (state.selNode) showBranch(state.selNode, (state.agg && state.agg.get(state.selNode)) || []);
    else listLoci(activeEvents());
  });
}

['tier','maxev','minbp','genesonly','certonly','showroot','q','xmode'].forEach(id =>
  el(id).addEventListener(id === 'q' ? 'input' : 'change', () => { state.selNode = null; render(); }));
el('collapse').onclick = () => { el('collapse').classList.toggle('on'); render(); };
el('expandall').onclick = () => { state.collapsed.clear(); el('collapse').classList.remove('on'); render(); };
window.addEventListener('resize', () => render());
render();
</script>
</body>
</html>
"""


def run(tree_path, outgroup, events_path, out_path, gff=None, lineages=None,
        tiers=("confirmed", "provisional"), title=None):
    data = build(tree_path, outgroup, events_path, gff=gff, lineages=lineages, tiers=tuple(tiers))
    title = title or "Deletion losses on %s" % os.path.basename(tree_path)
    html = (PAGE.replace("__TITLE__", title)
                .replace("__DATA__", json.dumps(data, separators=(",", ":"))))
    with open(out_path, "w") as fh:
        fh.write(html)
    print("%s: %.1f KB  (%d tips, %d loci, %d events, %d rows skipped by tier)"
          % (out_path, os.path.getsize(out_path) / 1024, data["meta"]["n_tips"],
             data["meta"]["n_loci"], data["meta"]["n_events"], data["meta"]["skipped_rows"]))
