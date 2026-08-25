#!/usr/bin/env python
"""
prolif_events.py  -  ONE script, top to bottom, for ProLIF interaction-event
analysis.

Pipeline (all in this file):
  1. Load ProLIF interactions_per_frame.csv; optionally keep/drop interaction
     types (--interactions / --exclude).
  2. Collapse to a residue-resolved binary engagement matrix (frames x residues).
  3. Detect events by PELT change-point detection (ruptures) + Otsu residue
     labelling.  --cost bernoulli | l2 | both  (default both -> runs each into
     its own subfolder Bernoulli/ and Gaussian/).
  4. Recurrence grouping (exact residue-set match) PLUS Jaccard similarity
     (pairwise residue-set overlap) so near-identical sets can be judged
     without a hard threshold.
  5. If --clusters is given: associate each event with the ligand conformational
     clusters (frame_vs_cluster.txt).
  6. Outputs per cost: events.csv, events_summary.txt, events_table.txt
     (aligned), events_with_clusters.csv, events_jaccard_matrix.csv,
     events_dendrogram.{png,pdf}, events_barcode.{png,pdf}, and two interactive
     HTMLs (barcode filter + event/cluster/Jaccard explorer).
  7. Prints wall-clock timing per cost and total.

Method justification (no hand-set duration/gap cutoffs): see
PENALTY_JUSTIFICATION.md. Jaccard/hierarchy only affect how events are COMPARED
(labelling), never how they are detected.

USAGE
  python prolif_events.py --prolif interactions_per_frame.csv \
        --clusters frame_vs_cluster.txt
  python prolif_events.py --prolif ... --cost bernoulli
  python prolif_events.py --prolif ... --exclude VdWContact
  python prolif_events.py --prolif ... --interactions HBAcceptor,HBDonor
"""
import argparse
import json
import os
import re
import sys
import time
from collections import Counter, OrderedDict

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

import ruptures as rpt

try:
    import plotly
    HAVE_PLOTLY = True
except Exception:
    HAVE_PLOTLY = False


# =========================================================================== #
#  shared helpers
# =========================================================================== #
def resnum(residue):
    m = re.search(r"(\d+)", str(residue))
    return int(m.group(1)) if m else 0


def clean_res(r):
    return str(r).replace(".0", "")


INTERACTION_COLORS = OrderedDict([
    ("Hydrophobic", "#4C72B0"), ("HBDonor", "#DD8452"), ("HBAcceptor", "#55A868"),
    ("PiStacking", "#C44E52"), ("PiCation", "#8172B3"), ("CationPi", "#937860"),
    ("Anionic", "#DA8BC3"), ("Cationic", "#8C8C8C"), ("XBAcceptor", "#CCB974"),
    ("XBDonor", "#64B5CD"), ("VdWContact", "#BBBBBB"),
])


def color_for(interaction):
    return INTERACTION_COLORS.get(interaction, "#333333")


def otsu_threshold(values, nbins=256):
    """Otsu (1979): threshold maximising between-class variance."""
    v = np.asarray(values, float); v = v[np.isfinite(v)]
    if v.size == 0:
        return 0.0
    lo, hi = float(v.min()), float(v.max())
    if hi <= lo:
        return lo
    hist, edges = np.histogram(v, bins=nbins, range=(lo, hi))
    hist = hist.astype(float); centers = 0.5 * (edges[:-1] + edges[1:])
    w_b = np.cumsum(hist); w_f = hist.sum() - w_b
    csum = np.cumsum(hist * centers); total = csum[-1]
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_b = csum / w_b; mean_f = (total - csum) / w_f
        var_between = w_b * w_f * (mean_b - mean_f) ** 2
    var_between[~np.isfinite(var_between)] = -1.0
    return float(centers[int(np.argmax(var_between))])


# =========================================================================== #
#  load + signal
# =========================================================================== #
def load_prolif_bool(path):
    df = pd.read_csv(path, header=[0, 1, 2], index_col=0)
    cols = [(str(p), str(i)) for (_lig, p, i) in df.columns]
    df.columns = pd.MultiIndex.from_tuples(cols, names=["residue", "interaction"])
    idx = pd.to_numeric(df.index, errors="coerce")
    df = df[idx.notna()]; df.index = idx[idx.notna()].astype(int)
    return df.apply(lambda c: c.astype(str).str.strip().str.lower().eq("true"))


def filter_interactions(bool_df, keep, drop):
    if keep:
        cols = [c for c in bool_df.columns if c[1].lower() in keep]
        return bool_df[cols], f"only {sorted(keep)}"
    if drop:
        cols = [c for c in bool_df.columns if c[1].lower() not in drop]
        return bool_df[cols], f"excluding {sorted(drop)}"
    return bool_df, "all"


def residue_engagement(bool_df):
    residues = sorted({r for (r, _i) in bool_df.columns}, key=resnum)
    data = {r: bool_df.loc[:, [c for c in bool_df.columns if c[0] == r]].any(axis=1).values
            for r in residues}
    E = pd.DataFrame(data, index=bool_df.index)
    return E.loc[:, E.any(axis=0)]


# =========================================================================== #
#  detection (PELT + Otsu)
# =========================================================================== #
class BernoulliCost(rpt.base.BaseCost):
    """-2 x Bernoulli log-likelihood of a segment (exact for 0/1 data)."""
    model = "bernoulli"; min_size = 1

    def fit(self, signal):
        self.signal = np.asarray(signal, float)
        self.cum = np.vstack([np.zeros(self.signal.shape[1]),
                              np.cumsum(self.signal, axis=0)])
        return self

    def error(self, start, end):
        L = end - start
        if L <= 0:
            return 0.0
        k = self.cum[end] - self.cum[start]; p = k / L
        ll = np.zeros_like(p); m = (p > 0.0) & (p < 1.0)
        ll[m] = k[m] * np.log(p[m]) + (L - k[m]) * np.log(1.0 - p[m])
        return float(-2.0 * ll.sum())


def bic_penalty(signal, cost):
    n, d = signal.shape
    if cost == "l2":
        sigma2 = float(signal.var(axis=0).mean())
        return d * np.log(n) * sigma2, sigma2
    return d * np.log(n), None


def segment(signal, pen, min_size, jump, cost):
    if cost == "l2":
        algo = rpt.Pelt(model="l2", min_size=min_size, jump=jump).fit(signal)
    else:
        algo = rpt.Pelt(custom_cost=BernoulliCost(), min_size=min_size,
                        jump=jump).fit(signal)
    bkps = algo.predict(pen=pen)
    segs, prev = [], 0
    for b in bkps:
        segs.append((prev, b)); prev = b
    return segs


def label_events(signal, segs, frames, residues, tau=None):
    fracs = [signal[a:b].mean(axis=0) for (a, b) in segs]
    if tau is None:
        pooled = np.concatenate(fracs) if fracs else np.array([0.0])
        tau = otsu_threshold(pooled)
    events = []
    for (a, b), fr in zip(segs, fracs):
        involved = [residues[j] for j in np.where(fr > tau)[0]]
        if not involved:
            continue
        involved = sorted(involved, key=resnum)
        events.append(dict(residues=involved, start_frame=int(frames[a]),
                           end_frame=int(frames[b - 1]), duration=int(b - a)))
    return events, tau


def merge_adjacent(events):
    """Merge consecutive events with the SAME residue set that are frame-contiguous
    into one event -- a new event should start only when the residue SET changes.
    (PELT can place change-points inside a constant-set stretch from per-frame
    fluctuations, splitting one real event into several.)"""
    if not events:
        return events
    merged = [dict(events[0])]
    for ev in events[1:]:
        prev = merged[-1]
        if ev["residues"] == prev["residues"] and ev["start_frame"] == prev["end_frame"] + 1:
            prev["end_frame"] = ev["end_frame"]
            prev["duration"] = prev["end_frame"] - prev["start_frame"] + 1
        else:
            merged.append(dict(ev))
    return merged


def add_recurrence(events):
    groups, order = {}, []
    for ev in events:
        key = frozenset(ev["residues"])
        if key not in groups:
            groups[key] = len(order) + 1; order.append(key)   # 1-based group IDs
    sizes = Counter(frozenset(ev["residues"]) for ev in events)
    for ev in events:
        key = frozenset(ev["residues"])
        ev["recurrence_group"] = groups[key]; ev["group_size"] = sizes[key]
    return events


# =========================================================================== #
#  Jaccard + hierarchical clustering
# =========================================================================== #
def jaccard_matrix(evs):
    sets = [set(e["res_clean"]) for e in evs]
    n = len(sets); M = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            u = sets[i] | sets[j]
            v = len(sets[i] & sets[j]) / len(u) if u else 0.0
            M[i, j] = M[j, i] = v
    return M


def write_jaccard_csv(evs, M, path):
    labels = [f"E{e['id']}" for e in evs]
    pd.DataFrame(M, index=labels, columns=labels).to_csv(path)


# =========================================================================== #
#  clusters
# =========================================================================== #
def load_clusters(path):
    mapping = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            if len(p) < 2:
                continue
            try:
                mapping[int(p[0])] = int(float(p[1]))
            except ValueError:
                continue
    return mapping


def event_cluster_counts(start, end, cluster_map, offset):
    c = Counter()
    for f in range(int(start), int(end) + 1):
        cl = cluster_map.get(f + offset)
        if cl is not None:
            c[cl] += 1
    return c


def cluster_summary(counts):
    if not counts:
        return "", 0, ""
    ordered = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    return ";".join(f"{c}:{n}" for c, n in ordered), len(counts), ordered[0][0]


# =========================================================================== #
#  text outputs
# =========================================================================== #
def events_dataframe(evs):
    rows = []
    for e in evs:
        rows.append(OrderedDict([
            ("event_id", e["id"]), ("recurrence_group", e["group"]),
            ("group_size", e["group_size"]), ("n_residues", len(e["res_clean"])),
            ("residues", ";".join(e["res_clean"])),
            ("start_frame", e["start"]), ("end_frame", e["end"]),
            ("duration", e["duration"]),
        ]))
    return pd.DataFrame(rows)


def add_cluster_columns(df, evs):
    df = df.copy()
    df["dominant_cluster"] = [e.get("dom", "") for e in evs]
    df["n_clusters"] = [e.get("ncl", 0) for e in evs]
    df["cluster_breakdown"] = [e.get("breakdown", "") for e in evs]
    return df


def write_table_txt(df, out_path):
    numeric = [c for c in ["event_id", "recurrence_group", "group_size",
                           "n_residues", "start_frame", "end_frame", "duration",
                           "dominant_cluster", "n_clusters"] if c in df.columns]
    longcols = [c for c in ["residues", "cluster_breakdown"] if c in df.columns]
    cols = numeric + longcols
    alias = {"event_id": "event", "recurrence_group": "grp", "group_size": "x",
             "n_residues": "nres", "start_frame": "start", "end_frame": "end",
             "duration": "dur", "dominant_cluster": "dom_cl", "n_clusters": "ncl",
             "residues": "residues",
             "cluster_breakdown": "cluster_breakdown (cluster:frames)"}
    disp = {c: [str(v) for v in df[c]] for c in cols}
    width = {c: max([len(alias[c])] + [len(x) for x in disp[c]]) for c in cols}

    def row(get):
        return "  ".join((get(c).rjust(width[c]) if c in numeric
                          else get(c).ljust(width[c])) for c in cols).rstrip()

    lines = [row(lambda c: alias[c]), "  ".join("-" * width[c] for c in cols)]
    for i in range(len(df)):
        lines.append(row(lambda c: disp[c][i]))
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_summary(evs, tau, pen, beta_bic, cost, n, d, filt, path):
    ngroups = len({e["group"] for e in evs})
    recurring = sum(1 for g in {e["group"] for e in evs}
                    if sum(1 for e in evs if e["group"] == g) > 1)
    L = [f"ProLIF event detection summary",
         f"  method        : PELT ({cost}) change-point + Otsu labelling",
         f"  interactions  : {filt}",
         f"  penalty beta  : {pen:.4g}  (BIC default = {beta_bic:.4g})",
         f"  Otsu tau      : {tau:.4f}",
         f"  frames        : {n}   engaged residues: {d}",
         f"  TOTAL EVENTS  : {len(evs)}",
         f"  unique residue-sets: {ngroups}  (recurring: {recurring})", "",
         f"    {'id':>3} {'grp':>3} {'x':>2}  {'frames':<15} {'dur':>5}  residues"]
    for e in evs:
        L.append(f"    {e['id']:>3} {e['group']:>3} {e['group_size']:>2}  "
                 f"{str(e['start'])+'-'+str(e['end']):<15} {e['duration']:>5}  "
                 f"{';'.join(e['res_clean'])}")
    open(path, "w").write("\n".join(L) + "\n")


# =========================================================================== #
#  static barcode plot
# =========================================================================== #
def make_barcode(bool_df, evs, out_base, cost, pen, tau):
    cols = sorted([c for c in bool_df.columns if bool_df[c].any()],
                  key=lambda c: (resnum(c[0]), c[1]))
    n_rows = len(cols); row_of = {c: i for i, c in enumerate(cols)}
    frames = bool_df.index.values
    fig, ax = plt.subplots(figsize=(15, max(6, 0.30 * n_rows + 1.5)))
    for c in cols:
        xs = frames[bool_df[c].values]
        if xs.size:
            ax.scatter(xs, np.full(xs.size, row_of[c]), marker="|",
                       color=color_for(c[1]), alpha=0.55, s=42, linewidths=0.7)
    rows_by_res = {}
    for c in cols:
        rows_by_res.setdefault(c[0], []).append(row_of[c])
    pal = plt.get_cmap("tab20")
    for e in evs:
        ecolor = pal(e["group"] % 20); top = None
        for res in e["residues"]:
            rws = rows_by_res.get(res)
            if not rws:
                continue
            r0, r1 = min(rws), max(rws); top = r0 if top is None else min(top, r0)
            ax.add_patch(Rectangle((e["start"] - 0.5, r0 - 0.45),
                                   (e["end"] - e["start"] + 1), (r1 - r0 + 0.9),
                                   fill=False, edgecolor=ecolor, linewidth=1.7))
        if top is not None:
            ax.text(e["start"], top - 0.7, f"E{e['id']}", fontsize=7,
                    color=ecolor, weight="bold", ha="left", va="bottom")
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([f"{r}  {i}" for (r, i) in cols], fontsize=7)
    ax.set_ylim(-1.5, n_rows); ax.set_xlabel("Frame"); ax.invert_yaxis()
    ax.set_title(f"ProLIF barcode with events  (cost={cost}, penalty={pen:.3g}, "
                 f"Otsu tau={tau:.3f}) — {len(evs)} events")
    ax.grid(axis="x", alpha=0.2)
    seen, handles = set(), []
    for (_r, it) in cols:
        if it not in seen:
            seen.add(it); handles.append(Patch(facecolor=color_for(it), label=it))
    handles.append(Patch(facecolor="white", edgecolor="black", label="event box"))
    ax.legend(handles=handles, bbox_to_anchor=(1.01, 1), loc="upper left",
              fontsize=8, frameon=False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_base}.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)


# =========================================================================== #
#  interactive barcode HTML (residue barcode + events; filter by residue/group)
# =========================================================================== #
def make_barcode_html(bool_df, evs, out_path, title):
    residues = sorted({r for (r, _i) in bool_df.columns}, key=resnum)
    frames = bool_df.index.values
    res_data = OrderedDict()
    for r in residues:
        per_int = {}
        for c in [c for c in bool_df.columns if c[0] == r]:
            xs = frames[bool_df[c].values]
            if xs.size:
                per_int[c[1]] = xs.astype(int).tolist()
        if per_int:
            res_data[r] = per_int
    residues = [r for r in residues if r in res_data]
    data = dict(residues=residues, resnum={r: resnum(r) for r in residues},
                res_data=res_data,
                colors={it: color_for(it) for it in INTERACTION_COLORS},
                default_color="#333333", title=title,
                events=[dict(id=e["id"], group=e["group"], size=e["group_size"],
                             start=e["start"], end=e["end"],
                             residues=e["residues"]) for e in evs])
    html = _BARCODE_HTML.replace("/*__PLOTLYJS__*/", plotly.offline.get_plotlyjs())
    html = html.replace("/*__DATA__*/", json.dumps(data))
    open(out_path, "w").write(html)


_BARCODE_HTML = r"""<!doctype html>
<html><head><meta charset="utf-8"><title>ProLIF barcode + events</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{position:sticky;top:0;background:#f7f7f7;
 border-bottom:1px solid #ccc;padding:10px 14px;z-index:10;} #c input{padding:4px 6px;}
 #c label{margin-right:14px;} #hint{color:#666;font-size:12px;margin-top:4px;}
 button{padding:4px 10px;cursor:pointer;} #plot{width:100%;}
</style>
<script>/*__PLOTLYJS__*/</script></head><body>
<div id="c">
 <label>Residues: <input id="fres" type="text" size="26" placeholder="e.g. LYS29, 88, GLU118"></label>
 <label>Groups: <input id="fgrp" type="text" size="12" placeholder="e.g. 2,4"></label>
 <label><input id="frec" type="checkbox"> recurring only (x&gt;1)</label>
 <button onclick="render()">Show</button><button onclick="reset()">Reset</button>
 <div id="hint">One row per (residue, interaction), coloured by interaction type;
   boxes = detected events (coloured by recurrence group). Multiple residues/groups
   allowed. Empty = all. Zoom/pan/hover enabled.</div>
</div>
<div id="plot"></div>
<script>
const DATA=/*__DATA__*/;
const GP=["#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b","#e377c2",
 "#7f7f7f","#bcbd22","#17becf","#393b79","#637939","#8c6d31","#843c39","#7b4173",
 "#5254a3","#8ca252","#bd9e39","#ad494a","#a55194","#6b6ecf","#b5cf6b","#e7ba52","#d6616b"];
function gcol(g){return GP[((g%GP.length)+GP.length)%GP.length];}
function toks(s){return s.split(/[,\s]+/).map(t=>t.trim()).filter(t=>t.length);}
function resMatch(res,tk){if(!tk.length)return true;const nm=res.toLowerCase(),nu=String(DATA.resnum[res]);
 for(const t of tk){const q=t.toLowerCase();if(nm.includes(q)||q===nu)return true;}return false;}

function render(){
 const rtk=toks(document.getElementById("fres").value);
 const gtk=toks(document.getElementById("fgrp").value).map(Number).filter(x=>!isNaN(x));
 const rec=document.getElementById("frec").checked;
 const gset=new Set(gtk);
 let events=DATA.events.slice();
 if(gset.size)events=events.filter(e=>gset.has(e.group));
 if(rec)events=events.filter(e=>e.size>1);
 let vis;const rf=rtk.length>0,ef=gset.size>0||rec;
 if(rf){vis=DATA.residues.filter(r=>resMatch(r,rtk));
   if(ef){const inE=new Set();events.forEach(e=>e.residues.forEach(r=>inE.add(r)));vis=vis.filter(r=>inE.has(r));}}
 else if(ef){const inE=new Set();events.forEach(e=>e.residues.forEach(r=>inE.add(r)));vis=DATA.residues.filter(r=>inE.has(r));}
 else vis=DATA.residues.slice();
 events=events.filter(e=>e.residues.some(r=>vis.includes(r)));
 // rows = (residue,interaction) for visible residues
 const rows=[];vis.forEach(r=>{for(const it in DATA.res_data[r])rows.push([r,it]);});
 const rowOf={};rows.forEach((rc,i)=>rowOf[rc[0]+"|"+rc[1]]=i);
 const byType={};
 rows.forEach((rc,i)=>{const [r,it]=rc;const d=byType[it]||(byType[it]={x:[],y:[],t:[]});
   for(const f of DATA.res_data[r][it]){d.x.push(f);d.y.push(i);d.t.push(r+" | "+it+" | frame "+f);}});
 const traces=[];for(const it in byType){const d=byType[it];
   traces.push({x:d.x,y:d.y,text:d.t,mode:"markers",type:"scatter",name:it,hoverinfo:"text",
     marker:{symbol:"line-ns",size:7,line:{width:1.4},color:(DATA.colors[it]||DATA.default_color)}});}
 const rowsByRes={};rows.forEach((rc,i)=>{(rowsByRes[rc[0]]=rowsByRes[rc[0]]||[]).push(i);});
 const shapes=[],annos=[];
 events.forEach(e=>{const col=gcol(e.group);let top=null;
   e.residues.forEach(r=>{if(!(r in rowsByRes))return;const rw=rowsByRes[r],r0=Math.min(...rw),r1=Math.max(...rw);
     top=(top===null)?r0:Math.min(top,r0);
     shapes.push({type:"rect",x0:e.start-0.5,x1:e.end+0.5,y0:r0-0.42,y1:r1+0.42,line:{color:col,width:2},layer:"above"});});
   if(top!==null)annos.push({x:e.start,y:top-0.55,text:"E"+e.id+" (g"+e.group+")",showarrow:false,
     font:{color:col,size:10},xanchor:"left",yanchor:"bottom"});});
 Plotly.react("plot",traces,{title:DATA.title+" — "+vis.length+" residue(s), "+events.length+" event(s)",
   xaxis:{title:"Frame"},yaxis:{tickmode:"array",tickvals:rows.map((rc,i)=>i),
     ticktext:rows.map(rc=>rc[0]+"  "+rc[1]),autorange:"reversed",tickfont:{size:9}},
   height:Math.max(300,20*rows.length+150),hovermode:"closest",shapes:shapes,annotations:annos,
   margin:{l:150,r:20,t:50,b:50},legend:{title:{text:"interaction"}}},{responsive:true});
}
function reset(){document.getElementById("fres").value="";document.getElementById("fgrp").value="";
 document.getElementById("frec").checked=false;render();}
["fres","fgrp"].forEach(id=>document.getElementById(id)
  .addEventListener("keydown",e=>{if(e.key==="Enter")render();}));
render();
</script></body></html>
"""


# =========================================================================== #
#  interactive explorer HTML (events / clusters / groups + Jaccard heatmap)
# =========================================================================== #
def write_explorer_html(evs, cluster_map, M, out_path, title):
    # Frames are already in cpptraj (1-based) numbering (shifted in main), the
    # same numbering as cluster_map keys and frame_vs_cluster.txt. Index
    # cluster_of directly BY cpptraj frame number so the explorer's frame axis
    # and cluster rug line up exactly with frame_vs_cluster.txt.
    maxf = max(cluster_map) if cluster_map else max((e["end"] for e in evs), default=0)
    cluster_of = [None] * (maxf + 1)
    for f, cl in (cluster_map or {}).items():
        if 0 <= f <= maxf:
            cluster_of[f] = cl
    n = maxf + 1
    data = dict(
        n=n, cluster_of=cluster_of, has_clusters=bool(cluster_map),
        jaccard=[[round(float(x), 4) for x in row] for row in M.tolist()],
        title=title,
        events=[dict(id=e["id"], group=e["group"], size=e["group_size"],
                     start=e["start"], end=e["end"], residues=";".join(e["res_clean"]),
                     resList=e["res_clean"]) for e in evs])
    html = _EXPLORER_HTML.replace("/*__PLOTLYJS__*/", plotly.offline.get_plotlyjs())
    html = html.replace("/*__DATA__*/", json.dumps(data))
    open(out_path, "w").write(html)


_EXPLORER_HTML = r"""<!doctype html>
<html><head><meta charset="utf-8"><title>Event explorer</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{position:sticky;top:0;background:#f7f7f7;
 border-bottom:1px solid #ccc;padding:10px 14px;z-index:10;} #c input{padding:4px 6px;}
 #c label{margin-right:14px;} #hint{color:#666;font-size:12px;margin-top:4px;}
 button{padding:4px 10px;cursor:pointer;} .panel{width:100%;}
 h3{margin:14px;font-family:sans-serif;}
</style>
<script>/*__PLOTLYJS__*/</script></head><body>
<div id="c">
 <label>Cluster #: <input id="cl" type="text" size="8" placeholder="e.g. 1 or 0,1"></label>
 <label>Event #: <input id="ev" type="text" size="12" placeholder="e.g. 3,13,15"></label>
 <label>Group #: <input id="gp" type="text" size="12" placeholder="e.g. 2,4"></label>
 <button onclick="render()">Show</button><button onclick="reset()">Reset</button>
 <div id="hint">Multiple values allowed (comma/space). Cluster# &rarr; its frames;
  Event/Group# &rarr; those events; Cluster+Event/Group &rarr; that cluster
  highlighted inside those events. The Jaccard heatmap shows residue-set
  similarity among the shown events (ascending event order).</div>
 <div style="margin-top:8px;border-top:1px solid #ddd;padding-top:6px;">
  <label>Jaccard of event <input id="ja" type="text" size="5"> and event
   <input id="jb" type="text" size="5"></label>
  <button onclick="pairJac()">Compute</button>
  <span id="jres" style="margin-left:10px;font-weight:bold;color:#c0392b;"></span>
 </div>
</div>
<h3>Event timeline / cluster association</h3><div id="plot" class="panel"></div>
<h3>Jaccard similarity of events (residue-set overlap)</h3><div id="jac" class="panel"></div>
<script>
const DATA=/*__DATA__*/;
const PAL=["#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b","#e377c2",
 "#7f7f7f","#bcbd22","#17becf","#393b79","#637939","#8c6d31","#843c39","#7b4173",
 "#5254a3","#8ca252","#bd9e39","#ad494a","#a55194","#6b6ecf","#b5cf6b","#e7ba52","#d6616b"];
function gcol(g){return PAL[((g%PAL.length)+PAL.length)%PAL.length];}
function toks(s){return s.split(/[,\s]+/).map(t=>t.trim()).filter(t=>t.length).map(Number).filter(x=>!isNaN(x));}
function idxById(){const m={};DATA.events.forEach((e,i)=>m[e.id]=i);return m;}

function render(){
 const clSet=new Set(toks(document.getElementById("cl").value));
 const evTok=toks(document.getElementById("ev").value);
 const gpTok=toks(document.getElementById("gp").value);
 const evFilter=evTok.length||gpTok.length;
 let shown = evFilter ? DATA.events.filter(e=>evTok.includes(e.id)||gpTok.includes(e.group))
                      : DATA.events.slice();
 shown.sort((a,b)=>a.start-b.start);

 // ---- timeline ----
 const traces=[],shapes=[],annos=[],hx=[],hy=[],ht=[];
 shown.forEach((e,i)=>{const col=gcol(e.group);
   shapes.push({type:"rect",x0:e.start,x1:e.end,y0:i-0.3,y1:i+0.3,fillcolor:col,
     opacity:0.35,line:{color:col,width:1},layer:"below"});
   annos.push({x:e.start,y:i+0.42,text:"E"+e.id+" g"+e.group,showarrow:false,
     font:{size:9,color:col},xanchor:"left",yanchor:"bottom"});
   hx.push((e.start+e.end)/2);hy.push(i);
   ht.push("E"+e.id+" (group "+e.group+", x"+e.size+")<br>frames "+e.start+"-"+e.end+"<br>"+e.residues);});
 traces.push({x:hx,y:hy,text:ht,mode:"markers",type:"scatter",name:"events",
   hoverinfo:"text",marker:{size:8,color:"rgba(0,0,0,0.25)"}});
 if(clSet.size && DATA.has_clusters){
   const rx=[],ry=[],rt=[];
   shown.forEach((e,i)=>{for(let f=e.start;f<=e.end;f++){if(clSet.has(DATA.cluster_of[f])){
     rx.push(f);ry.push(i);rt.push("frame "+f+" | cluster "+DATA.cluster_of[f]+" | E"+e.id);}}});
   traces.push({x:rx,y:ry,text:rt,mode:"markers",type:"scatter",name:"cluster in event",
     hoverinfo:"text",marker:{symbol:"line-ns",size:12,line:{width:2},color:"#e41a1c"}});
   const bx=[],bt=[];
   for(let f=0;f<DATA.cluster_of.length;f++){if(clSet.has(DATA.cluster_of[f])){
     bx.push(f);bt.push("frame "+f+" | cluster "+DATA.cluster_of[f]);}}
   traces.push({x:bx,y:bx.map(()=>-2),text:bt,mode:"markers",type:"scatter",
     name:"cluster (all frames)",hoverinfo:"text",
     marker:{symbol:"line-ns",size:10,line:{width:1.3},color:"#377eb8"}});
 }
 const k=shown.length;
 const tv=shown.map((e,i)=>i),tt=shown.map(e=>"E"+e.id+" "+e.residues);
 if(clSet.size&&DATA.has_clusters){tv.push(-2);tt.push("cluster (all)");}
 Plotly.react("plot",traces,{title:DATA.title+" — "+k+" event(s)",
   xaxis:{title:"Frame",range:[-1,DATA.n]},
   yaxis:{tickvals:tv,ticktext:tt,autorange:"reversed",tickfont:{size:9}},
   height:Math.max(300,26*k+200),hovermode:"closest",shapes:shapes,annotations:annos,
   margin:{l:180,r:20,t:50,b:50}},{responsive:true});

 // ---- Jaccard heatmap (shown events, hierarchical order) ----
 const byId=idxById();
 // sequential ascending by event id (x: left->right, y: bottom->top)
 const ordered=shown.slice().sort((a,b)=>a.id-b.id).map(e=>byId[e.id]);
 if(ordered.length>=2){
   const z=ordered.map(a=>ordered.map(b=>DATA.jaccard[a][b]));
   const labels=ordered.map(i=>"E"+DATA.events[i].id+" g"+DATA.events[i].group);
   const text=ordered.map(a=>ordered.map(b=>{
     const A=new Set(DATA.events[a].resList),shared=DATA.events[b].resList.filter(r=>A.has(r));
     return "E"+DATA.events[a].id+" vs E"+DATA.events[b].id+"<br>Jaccard "+
       DATA.jaccard[a][b].toFixed(2)+"<br>shared: "+(shared.join(",")||"none");}));
   Plotly.react("jac",[{z:z,x:labels,y:labels,text:text,type:"heatmap",
     colorscale:"YlOrRd",zmin:0,zmax:1,hoverinfo:"text",xgap:3,ygap:3,
     texttemplate:"%{z:.2f}",textfont:{size:9},
     colorbar:{title:"Jaccard"}}],
     {title:"Residue-set similarity ("+ordered.length+" events, ascending order)",
      plot_bgcolor:"#eeeeee",
      xaxis:{tickfont:{size:9},showgrid:false,type:"category"},
      yaxis:{tickfont:{size:9},showgrid:false,type:"category"},
      height:Math.max(300,26*ordered.length+160),margin:{l:120,r:20,t:50,b:120}},
     {responsive:true});
 }else{
   Plotly.react("jac",[],{title:"Jaccard heatmap needs >= 2 shown events",height:200});
 }
}
function pairJac(){
 const a=parseInt(document.getElementById("ja").value);
 const b=parseInt(document.getElementById("jb").value);
 const m=idxById();const out=document.getElementById("jres");
 if(!(a in m)||!(b in m)){out.textContent="enter two valid event ids";return;}
 const ia=m[a],ib=m[b],jv=DATA.jaccard[ia][ib];
 const A=new Set(DATA.events[ia].resList);
 const shared=DATA.events[ib].resList.filter(r=>A.has(r));
 const uni=new Set([...DATA.events[ia].resList,...DATA.events[ib].resList]);
 out.textContent="E"+a+" vs E"+b+":  Jaccard = "+jv.toFixed(3)+
   "   ("+shared.length+" shared / "+uni.size+" total"+
   (shared.length?": "+shared.join(", "):"")+")";
}
function reset(){["cl","ev","gp"].forEach(id=>document.getElementById(id).value="");render();}
["cl","ev","gp"].forEach(id=>document.getElementById(id)
   .addEventListener("keydown",e=>{if(e.key==="Enter")render();}));
["ja","jb"].forEach(id=>document.getElementById(id)
   .addEventListener("keydown",e=>{if(e.key==="Enter")pairJac();}));
render();
</script></body></html>
"""


# =========================================================================== #
#  one full analysis for a given cost
# =========================================================================== #
def run_one(bool_df, cost, out_dir, args, cluster_map, filt_desc):
    t0 = time.time()
    os.makedirs(out_dir, exist_ok=True)
    E = residue_engagement(bool_df)
    signal = E.values.astype(float); frames = E.index.values
    residues = list(E.columns); n, d = signal.shape

    beta_bic, _ = bic_penalty(signal, cost)
    pen = args.penalty if args.penalty is not None else beta_bic * args.penalty_scale
    segs = segment(signal, pen, args.min_size, args.jump, cost)
    events, tau = label_events(signal, segs, frames, residues)
    events = merge_adjacent(events)          # collapse consecutive same-residue-set segments
    events = add_recurrence(events)
    events.sort(key=lambda e: e["start_frame"])

    # canonical event list
    evs = []
    for i, e in enumerate(events, 1):
        evs.append(dict(id=i, group=e["recurrence_group"], group_size=e["group_size"],
                        residues=e["residues"],
                        res_clean=[clean_res(r) for r in e["residues"]],
                        start=e["start_frame"], end=e["end_frame"],
                        duration=e["duration"]))

    # cluster association — event frames are already in cpptraj (1-based)
    # numbering (shifted in main), matching cluster_map keys, so offset = 0 here.
    if cluster_map:
        for e in evs:
            cnt = event_cluster_counts(e["start"], e["end"], cluster_map, 0)
            e["breakdown"], e["ncl"], e["dom"] = cluster_summary(cnt)

    df = events_dataframe(evs)
    df.to_csv(os.path.join(out_dir, "events.csv"), index=False)
    write_summary(evs, tau, pen, beta_bic, cost, n, d, filt_desc,
                  os.path.join(out_dir, "events_summary.txt"))

    # jaccard similarity (no hierarchical clustering)
    M = jaccard_matrix(evs)
    write_jaccard_csv(evs, M, os.path.join(out_dir, "events_jaccard_matrix.csv"))

    if cluster_map:
        cdf = add_cluster_columns(df, evs)
        cdf.to_csv(os.path.join(out_dir, "events_with_clusters.csv"), index=False)
        write_table_txt(cdf, os.path.join(out_dir, "events_table.txt"))
    else:
        write_table_txt(df, os.path.join(out_dir, "events_table.txt"))

    make_barcode(bool_df, evs, os.path.join(out_dir, "events_barcode"),
                 cost, pen, tau)

    if HAVE_PLOTLY:
        make_barcode_html(bool_df, evs,
                          os.path.join(out_dir, "events_barcode.html"),
                          os.path.basename(out_dir))
        write_explorer_html(evs, cluster_map, M,
                            os.path.join(out_dir, "event_explorer.html"),
                            os.path.basename(out_dir))

    dt = time.time() - t0
    print(f"  [{cost}] {len(evs)} events, {n} frames x {d} residues, "
          f"penalty {pen:.4g}, tau {tau:.3f}   ({dt:.1f}s)  -> {out_dir}")
    return dt


# =========================================================================== #
#  main
# =========================================================================== #
def main():
    ap = argparse.ArgumentParser(
        description="One-script ProLIF event analysis (detection + recurrence + "
                    "Jaccard/hierarchy + cluster association + plots).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--prolif", required=True, help="interactions_per_frame.csv")
    ap.add_argument("--clusters", default=None, help="cpptraj frame_vs_cluster.txt")
    ap.add_argument("--out-dir", default=None, help="output folder (default: folder of --prolif)")
    ap.add_argument("--cost", choices=["bernoulli", "l2", "both"], default="both",
                    help="segment cost; 'both' runs bernoulli AND l2 into subfolders")
    ap.add_argument("--interactions", default="",
                    help="keep ONLY these interaction types (comma, case-insensitive)")
    ap.add_argument("--exclude", default="",
                    help="drop these interaction types (comma, case-insensitive)")
    ap.add_argument("--penalty", type=float, default=None, help="PELT penalty (override BIC)")
    ap.add_argument("--penalty-scale", type=float, default=1.0, help="multiply BIC penalty")
    ap.add_argument("--min-size", type=int, default=1, help="min segment length (1 = none)")
    ap.add_argument("--jump", type=int, default=1, help="change-point grid (1 = every frame)")
    ap.add_argument("--cluster-offset", type=int, default=0,
                    help="added to the frame index from interactions_per_frame.csv. "
                         "That file is now 1-based (run_prolif.py), matching "
                         "frame_vs_cluster.txt, so default 0 (no shift).")
    args = ap.parse_args()

    if not os.path.isfile(args.prolif):
        sys.exit(f"ERROR: not found: {args.prolif}")
    out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.prolif))

    total0 = time.time()
    print(f"Loading {args.prolif}")
    bool_df = load_prolif_bool(args.prolif)
    keep = {s.strip().lower() for s in args.interactions.split(",") if s.strip()}
    drop = {s.strip().lower() for s in args.exclude.split(",") if s.strip()}
    bool_df, filt_desc = filter_interactions(bool_df, keep, drop)
    # Report frames in the cluster-file (cpptraj, 1-based) convention. ProLIF's
    # interactions_per_frame.csv is 0-based; cpptraj's frame_vs_cluster.txt is
    # 1-based (ProLIF frame N = cpptraj frame N + cluster_offset). Shift the frame
    # index HERE so every downstream output (events.csv, barcode, explorer) uses
    # the same numbering as frame_vs_cluster.txt. cluster_offset default = 1.
    bool_df.index = bool_df.index + args.cluster_offset
    print(f"  {bool_df.shape[0]} frames, {bool_df.shape[1]} (residue,interaction) "
          f"columns, interactions: {filt_desc}  "
          f"(frames shown 1-based, +{args.cluster_offset} to match frame_vs_cluster.txt)")
    if bool_df.shape[1] == 0:
        sys.exit("ERROR: no interaction columns left after filtering.")

    cluster_map = None
    if args.clusters:
        if os.path.isfile(args.clusters):
            cluster_map = load_clusters(args.clusters)
            print(f"  clusters: {len(cluster_map)} frame assignments")
        else:
            print(f"  [warn] clusters file not found: {args.clusters}")

    costs = ["bernoulli", "l2"] if args.cost == "both" else [args.cost]
    name = {"bernoulli": "Bernoulli", "l2": "Gaussian"}
    for cost in costs:
        od = os.path.join(out_dir, name[cost]) if args.cost == "both" else out_dir
        run_one(bool_df, cost, od, args, cluster_map, filt_desc)

    print(f"\nTOTAL wall time: {time.time() - total0:.1f}s")


if __name__ == "__main__":
    main()
