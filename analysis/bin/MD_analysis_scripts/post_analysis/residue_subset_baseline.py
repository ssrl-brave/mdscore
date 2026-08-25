#!/usr/bin/env python
"""
residue_subset_baseline.py  --  interpretable pre-ML baseline (Derek's push).

For EVERY non-empty subset of the 16 pocket residues (2^16 - 1 = 65,535 combinations),
restrict each system's MD events to those that ENGAGE the subset (event-forming residues
overlap the subset), take the system's BEST engaging event, rank all systems by an energy
metric, and count how many of the top-N are TRUE pocket binders.

Metrics (all "higher = better" after sign handling):
    dg   ->  best (most negative) MM-GBSA of engaging events        (lower ΔG better)
    le   ->  ligand efficiency  = -ΔG / heavy-atom-count            (higher better)
    bei  ->  binding-efficiency = -ΔG / (MW / 1000)                 (higher better)
LE and BEI use each system's constant HAC / MW, so they rank differently from ΔG.

"Bound" = experimental POCKET binder (adenosine/catalytic site).

Outputs (into --out-dir):
    residue_subset_baseline.csv.gz   every subset x metric, with bound@N / prec@N for each N
    residue_subset_baseline.html     top-K subsets (interactive: filter size/metric, sort by any N,
                                      click a row for its precision-vs-N curve)

Portable: all paths are CLI args with defaults; core count is user-specified (--cores).

USAGE
    conda activate mdpipe        # (or the env with pandas/numpy)
    python residue_subset_baseline.py --cores 16
    python residue_subset_baseline.py --events A/all_events.csv B/all_events.csv \\
           --meta rich_features.csv --resfile pocket_residues.txt --out-dir OUT --cores 32
"""
import argparse, glob, gzip, json, os, re
from itertools import combinations
import numpy as np
import pandas as pd
import multiprocessing as mp

# ---------- defaults (override with CLI args; nothing hardcoded is required) ----------
HERE = os.path.dirname(os.path.abspath(__file__))
DEF_EVENTS = ["/data/scratch/mansur/brave_systems/fragments_in/analysis_output/all_events.csv",
              "/home/mansur/Brave/fragments_out/analysis_output/all_events.csv"]
DEF_META = os.path.join(os.path.dirname(HERE), "rich_features.csv")   # binding_analysis/rich_features.csv
DEF_RESFILE = "/data/mansur/mac1_boltz_inliers/least_contacts/pocket_residues.txt"
DEF_NLIST = [10, 20, 30, 50, 75, 100, 150, 200, 300]
METRICS = ["dg", "le", "bei"]

# ---------- globals shared with worker processes (inherited via fork) ----------
EV_SYS = EV_PMASK = EV_DG = None          # per scored+pocket-touching event
POCKET = HAC = MW = None                  # per system (index aligned)
NSYS = 0
NLIST = DEF_NLIST


def resnum(tok):
    m = re.search(r"(\d+)", str(tok))
    return int(m.group(1)) if m else None


def load_pocket(resfile):
    txt = open(resfile).read()
    names = [t.upper() for t in dict.fromkeys(re.findall(r"[A-Za-z]{2,4}\d+", txt))]
    return names                                   # ordered list of 16 -> bit positions


def build_arrays(events_paths, meta_path, pocket_names):
    """Load events + per-system meta, return event arrays and per-system arrays."""
    pnum = [resnum(n) for n in pocket_names]
    bit_of = {n: i for i, n in enumerate(pnum)}    # residue number -> bit index

    ev = pd.concat([pd.read_csv(p) for p in events_paths], ignore_index=True)
    meta = pd.read_csv(meta_path, index_col=0)
    for c in ("pocket",):
        meta[c] = meta[c].astype(bool)

    systems = sorted(set(ev.system.unique()) & set(meta.index))
    sidx = {s: i for i, s in enumerate(systems)}

    # per-system arrays
    pocket = meta.loc[systems, "pocket"].values.astype(bool)
    mw = pd.to_numeric(meta.loc[systems, "mw"], errors="coerce").values.astype(float)
    if "hac" in meta.columns:
        hac = pd.to_numeric(meta.loc[systems, "hac"], errors="coerce").values.astype(float)
    else:                                          # derive HAC = -best_dG / best_LE if no column
        hac = (-pd.to_numeric(meta.loc[systems, "best_dG"], errors="coerce") /
               pd.to_numeric(meta.loc[systems, "best_LE"], errors="coerce")).round().values

    # keep only scored events (have MM-GBSA) that touch >=1 pocket residue
    ev = ev[ev.gb_mean.notna() & ev.system.isin(sidx)].copy()
    sys_arr, mask_arr, dg_arr = [], [], []
    for s, forming, gb in zip(ev.system.values, ev.event_forming_residues.values, ev.gb_mean.values):
        m = 0
        for tok in re.findall(r"[A-Za-z]{2,4}\d+", str(forming)):
            b = bit_of.get(resnum(tok))
            if b is not None:
                m |= (1 << b)
        if m == 0:
            continue                               # event touches no pocket residue -> irrelevant
        sys_arr.append(sidx[s]); mask_arr.append(m); dg_arr.append(float(gb))

    return (np.asarray(sys_arr, np.int32), np.asarray(mask_arr, np.int32),
            np.asarray(dg_arr, np.float64), pocket, hac, mw, systems)


def worker(sub_chunk):
    """Compute bound@N for a chunk of subset integers, all 3 metrics. Returns list of tuples."""
    out = []
    Ns = np.asarray(NLIST, np.int64)
    for S in sub_chunk:
        touch = (EV_PMASK & S) != 0
        if not touch.any():
            continue
        best = np.full(NSYS, np.inf)
        np.minimum.at(best, EV_SYS[touch], EV_DG[touch])   # best (min) ΔG per system among engaging events
        valid = np.isfinite(best)
        universe = int(valid.sum())
        if universe == 0:
            continue
        pk = POCKET[valid]
        npk_uni = int(pk.sum())
        bestv = best[valid]
        hacv = HAC[valid]; mwv = MW[valid]
        # metric scores (higher = better)
        scores = {
            "dg":  -bestv,                                   # lower ΔG -> higher score
            "le":  np.where(hacv > 0, -bestv / hacv, -np.inf),
            "bei": np.where(mwv > 0, -bestv / (mwv / 1000.0), -np.inf),
        }
        for mi, metric in enumerate(METRICS):
            order = np.argsort(-scores[metric], kind="stable")
            cumpk = np.cumsum(pk[order].astype(np.int64))
            caps = np.minimum(Ns, universe)
            bnd = cumpk[caps - 1]                            # bound in top-N for each N
            out.append((int(S), mi, universe, npk_uni, tuple(int(x) for x in bnd)))
    return out


def main():
    global EV_SYS, EV_PMASK, EV_DG, POCKET, HAC, MW, NSYS, NLIST
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter, description=__doc__)
    ap.add_argument("--events", nargs="+", default=DEF_EVENTS, help="one or more all_events.csv")
    ap.add_argument("--meta", default=DEF_META, help="per-system csv (index=system) with pocket, mw, hac")
    ap.add_argument("--resfile", default=DEF_RESFILE, help="pocket residues file (defines the 16)")
    ap.add_argument("--out-dir", default=os.path.dirname(DEF_META), help="output directory")
    ap.add_argument("--cores", type=int, default=max(1, mp.cpu_count() - 2), help="parallel worker processes")
    ap.add_argument("--nlist", type=int, nargs="+", default=DEF_NLIST, help="top-N cut-offs to score")
    ap.add_argument("--top-k", type=int, default=2000, help="rows kept for the interactive HTML")
    ap.add_argument("--max-size", type=int, default=16, help="cap subset size (for quick tests)")
    args = ap.parse_args()
    NLIST = sorted(args.nlist)
    os.makedirs(args.out_dir, exist_ok=True)

    pocket_names = load_pocket(args.resfile)
    assert len(pocket_names) == 16, f"expected 16 pocket residues, got {len(pocket_names)}"
    EV_SYS, EV_PMASK, EV_DG, POCKET, HAC, MW, systems = build_arrays(args.events, args.meta, pocket_names)
    NSYS = len(systems)
    base = POCKET.mean()
    print(f"systems={NSYS}  pocket-binders={int(POCKET.sum())}  base-rate={base:.3f}")
    print(f"scored pocket-touching events={len(EV_SYS)}  |  16 residues: {','.join(pocket_names)}")

    # all non-empty subsets of the 16 residues, optionally capped by size
    subs = [S for S in range(1, 1 << 16) if bin(S).count("1") <= args.max_size]
    print(f"subsets to evaluate: {len(subs)}  x {len(METRICS)} metrics  x {len(NLIST)} N-values")
    chunks = [subs[i::args.cores] for i in range(args.cores)]

    print(f"computing on {args.cores} cores ...", flush=True)
    if args.cores == 1:
        results = [r for r in worker(subs)]
    else:
        with mp.Pool(args.cores) as pool:
            results = [row for part in pool.map(worker, chunks) for row in part]
    print(f"rows computed: {len(results)}", flush=True)

    # ---- assemble table ----
    recs = []
    for S, mi, universe, npk_uni, bnd in results:
        bits = [i for i in range(16) if S & (1 << i)]
        rec = {"residues": ";".join(pocket_names[i] for i in bits), "size": len(bits),
               "metric": METRICS[mi], "universe": universe, "npk_universe": npk_uni,
               "base_rate": round(base, 4)}
        peak = 0.0
        for N, b in zip(NLIST, bnd):
            cap = min(N, universe)
            prec = b / cap if cap else 0.0
            rec[f"bnd{N}"] = b
            rec[f"prc{N}"] = round(prec, 4)
            peak = max(peak, prec)
        rec["bnd_all"] = npk_uni
        rec["prc_all"] = round(npk_uni / universe, 4) if universe else 0.0
        rec["peak_prec"] = round(peak, 4)
        rec["enrich_peak"] = round(peak / base, 3) if base else 0.0
        recs.append(rec)
    df = pd.DataFrame.from_records(recs).sort_values("peak_prec", ascending=False).reset_index(drop=True)

    full = os.path.join(args.out_dir, "residue_subset_baseline.csv.gz")
    df.to_csv(full, index=False, compression="gzip")
    print(f"wrote full table: {full}  ({len(df)} rows)")

    # ---- console: best per metric at a representative N=100 (or nearest) ----
    Nrep = min(NLIST, key=lambda n: abs(n - 100))
    print(f"\nTOP subsets by precision@{Nrep} (of {int(POCKET.sum())} binders, base {base:.1%}):")
    for metric in METRICS:
        sub = df[df.metric == metric].sort_values(f"prc{Nrep}", ascending=False).head(5)
        print(f"  [{metric}]")
        for _, r in sub.iterrows():
            print(f"    prec@{Nrep}={r[f'prc{Nrep}']:.0%}  bound={int(r[f'bnd{Nrep}'])}/{min(Nrep,int(r.universe))}"
                  f"  enrich={r[f'prc{Nrep}']/base:.2f}x  size={int(r['size'])}  [{r.residues}]")

    # HTML set = union of the top rows for EVERY (metric x N) so the true best at each N is always
    # shown (ranking by peak alone drops good mid-N rows: peak saturates on tiny-N spikes).
    ncols = [f"prc{N}" for N in NLIST] + ["prc_all", "peak_prec"]
    per = max(30, args.top_k // (len(METRICS) * len(ncols)))
    keep = set()
    for metric in METRICS:
        dm = df[df.metric == metric]
        for col in ncols:
            keep |= set(dm.sort_values(col, ascending=False).head(per).index)
    html_df = df.loc[sorted(keep)].sort_values("prc100" if "prc100" in df else "peak_prec", ascending=False)
    write_html(html_df, os.path.join(args.out_dir, "residue_subset_baseline.html"),
               NLIST, base, int(POCKET.sum()), NSYS)
    print(f"wrote dashboard: {os.path.join(args.out_dir, 'residue_subset_baseline.html')}  "
          f"({len(html_df)} rows = union of top {per} per metric x N; true best at every N included)")


def write_html(df, path, nlist, base, nbind, nsys):
    cols_n = list(nlist) + ["all"]
    rows = []
    for _, r in df.iterrows():
        rows.append({"res": r.residues, "sz": int(r["size"]), "m": r.metric,
                     "uni": int(r.universe), "npk": int(r.npk_universe),
                     "prc": {str(N): float(r.get(f"prc{N}", 0)) for N in nlist} | {"all": float(r.prc_all)},
                     "bnd": {str(N): int(r.get(f"bnd{N}", 0)) for N in nlist} | {"all": int(r.bnd_all)},
                     "peak": float(r.peak_prec)})
    data = json.dumps(rows, separators=(",", ":"))
    ncols = json.dumps([str(c) for c in cols_n])
    html = HTML_TMPL.replace("__DATA__", data).replace("__NCOLS__", ncols) \
        .replace("__BASE__", f"{base:.3f}").replace("__NBIND__", str(nbind)).replace("__NSYS__", str(nsys))
    open(path, "w").write(html)


HTML_TMPL = r"""<!doctype html><html><head><meta charset="utf-8">
<title>Residue-subset baseline</title>
<style>
 body{font-family:system-ui,Arial,sans-serif;margin:16px;color:#1a1a1a;background:#fff}
 h1{font-size:18px;margin:0 0 4px} .sub{color:#666;font-size:13px;margin-bottom:12px}
 .ctl{display:inline-block;margin:0 14px 10px 0;font-size:13px} select,input{font-size:13px;padding:2px 4px}
 table{border-collapse:collapse;font-size:12px;width:100%} th,td{border:1px solid #e2e2e2;padding:3px 6px;text-align:right}
 th{background:#eef;position:sticky;top:0;cursor:pointer;white-space:nowrap} td.res{text-align:left;font-family:monospace;font-size:11px}
 tr:hover{background:#fbfbe8} .sel{background:#fff2c0!important}
 .heat{font-weight:600} #plot{margin-top:10px}
 .wrap{max-height:62vh;overflow:auto;border:1px solid #ddd}
</style></head><body>
<h1>Residue-subset interpretable baseline — MAC-1 pocket binders</h1>
<div class="sub">Each row = one subset of the 16 pocket residues, ranked by a metric. Cells = precision (% of top-N that are
true pocket binders). Base rate = __BASE__ (__NBIND__ binders / __NSYS__ systems). Click a row for its precision-vs-N curve.</div>
<div>
 <span class="ctl">Metric <select id="fMetric"><option value="">all</option><option>dg</option><option>le</option><option>bei</option></select></span>
 <span class="ctl">Size <input id="fSzMin" type="number" min="1" max="16" value="1" style="width:44px"> – <input id="fSzMax" type="number" min="1" max="16" value="16" style="width:44px"></span>
 <span class="ctl">Residue contains <input id="fRes" type="text" placeholder="e.g. ASP20" style="width:110px"></span>
 <span class="ctl">Sort by <select id="fSort"></select></span>
 <span class="ctl" id="count"></span>
</div>
<div class="wrap"><table id="tbl"><thead><tr id="head"></tr></thead><tbody id="body"></tbody></table></div>
<svg id="plot" width="640" height="200"></svg>
<script>
const DATA=__DATA__, NCOLS=__NCOLS__, BASE=parseFloat("__BASE__");
const fM=document.getElementById('fMetric'),fMin=document.getElementById('fSzMin'),fMax=document.getElementById('fSzMax'),
      fR=document.getElementById('fRes'),fS=document.getElementById('fSort');
NCOLS.forEach(n=>{let o=document.createElement('option');o.value='prc_'+n;o.text='precision @ '+n;fS.appendChild(o);});
{let o=document.createElement('option');o.value='peak';o.text='peak precision';fS.appendChild(o);}
fS.value = [...fS.options].some(o=>o.value==='prc_100') ? 'prc_100' : 'peak';   // default: sort by @100
// header
let h='<th>#</th><th class="res" style="text-align:left">residues</th><th>size</th><th>metric</th><th>universe</th>';
NCOLS.forEach(n=>h+='<th data-k="prc_'+n+'">@'+n+'</th>'); h+='<th data-k="peak">peak</th>';
document.getElementById('head').innerHTML=h;
function heat(p){ // 0..1 -> pale to strong
 let a=Math.max(0,Math.min(1,(p-BASE)/(1-BASE)));
 return 'background:rgba(34,110,200,'+(0.08+0.6*a).toFixed(2)+')';}
let selIdx=-1;
function view(){
 let m=fM.value, mn=+fMin.value, mx=+fMax.value, rs=fR.value.trim().toUpperCase(), sk=fS.value;
 let rows=DATA.map((d,i)=>[d,i]).filter(([d])=>(!m||d.m===m)&&d.sz>=mn&&d.sz<=mx&&(!rs||d.res.indexOf(rs)>=0));
 rows.sort((A,B)=>{let a=A[0],b=B[0]; let va=sk==='peak'?a.peak:a.prc[sk.slice(4)], vb=sk==='peak'?b.peak:b.prc[sk.slice(4)]; return vb-va;});
 let out='';
 rows.slice(0,1500).forEach(([d,i],rank)=>{
   out+='<tr data-i="'+i+'" class="'+(i===selIdx?'sel':'')+'"><td>'+(rank+1)+'</td><td class="res">'+d.res+'</td><td>'+d.sz+'</td><td>'+d.m+'</td><td>'+d.uni+'</td>';
   NCOLS.forEach(n=>{let p=d.prc[n];out+='<td class="heat" style="'+heat(p)+'">'+(100*p).toFixed(0)+'</td>';});
   out+='<td class="heat" style="'+heat(d.peak)+'">'+(100*d.peak).toFixed(0)+'</td></tr>';
 });
 document.getElementById('body').innerHTML=out;
 document.getElementById('count').textContent=rows.length+' subsets (showing '+Math.min(1500,rows.length)+')';
 [...document.querySelectorAll('#body tr')].forEach(tr=>tr.onclick=()=>{selIdx=+tr.dataset.i;view();plot(DATA[selIdx]);});
}
function plot(d){
 let svg=document.getElementById('plot'),W=640,H=200,pad=34;
 let xs=NCOLS.map(n=>n==='all'?d.uni:+n), ys=NCOLS.map(n=>d.prc[n]);
 let xmax=Math.max(...xs), s='';
 s+='<line x1="'+pad+'" y1="'+(H-pad)+'" x2="'+(W-8)+'" y2="'+(H-pad)+'" stroke="#999"/>';
 s+='<line x1="'+pad+'" y1="8" x2="'+pad+'" y2="'+(H-pad)+'" stroke="#999"/>';
 let by=(H-pad)-(H-pad-8)*(BASE); s+='<line x1="'+pad+'" y1="'+by+'" x2="'+(W-8)+'" y2="'+by+'" stroke="#c33" stroke-dasharray="4 3"/><text x="'+(W-70)+'" y="'+(by-3)+'" fill="#c33" font-size="10">base '+(100*BASE).toFixed(0)+'%</text>';
 let pts=xs.map((x,i)=>{let px=pad+(W-8-pad)*(x/xmax), py=(H-pad)-(H-pad-8)*ys[i]; return [px,py];});
 s+='<polyline fill="none" stroke="#226ec8" stroke-width="2" points="'+pts.map(p=>p.join(',')).join(' ')+'"/>';
 pts.forEach((p,i)=>{s+='<circle cx="'+p[0]+'" cy="'+p[1]+'" r="3" fill="#226ec8"/><text x="'+p[0]+'" y="'+(p[1]-6)+'" font-size="9" text-anchor="middle">'+(100*ys[i]).toFixed(0)+'</text>';});
 s+='<text x="'+(W/2)+'" y="'+(H-6)+'" text-anchor="middle" font-size="11">top-N  →</text>';
 s+='<text x="12" y="16" font-size="11">precision '+d.m+' ['+d.res+']</text>';
 svg.innerHTML=s;
}
[fM,fMin,fMax,fR,fS].forEach(e=>e.oninput=view);
document.querySelectorAll('#head th[data-k]').forEach(th=>th.onclick=()=>{fS.value=th.dataset.k;view();});
view();
</script></body></html>"""


if __name__ == "__main__":
    main()
