#!/usr/bin/env python
"""
pocket_tracker.py  --  two-pass binding-pocket detection + ligand occupancy.

PASS 1 (per frame, parallel across --cores):
  strip the ligand -> run fpocket -> for every pocket record center, volume,
  lining residues (1-based, matching cpptraj/ProLIF) and RADIUS = farthest
  lining-residue atom from the center.  Put the ligand back and flag each pocket as OCCUPIED (STRICT test) if >=1
  ligand atom lies inside one of the pocket's actual alpha spheres (distance to
  an alpha-sphere center <= that sphere's radius + --alpha-tol).
  A ligand may occupy several pockets in one frame -> all are reported.
  The raw fpocket findings (before any of our consolidation) are saved to
  raw_pockets.csv so you can see what fpocket itself reported.

PASS 2 (consolidation):
  fpocket has no memory across frames, so the same physical pocket appears with a
  different center/shape every frame.  We pool ALL per-frame pockets and cluster
  them by shared lining residues (Jaccard vs a running CORE residue set) into
  "consensus pockets".  Each consensus pocket gets a stable id and:
    - CORE residues (present in >=50% of its frames) vs VARIABLE residues,
    - prevalence (how many frames it exists),
    - volume over time (so you see it grow / shrink),
    - ligand occupancy over the trajectory.
  Consensus pockets are ranked by prevalence (id 0 = most prevalent / "real").

OUTPUTS (in --out-dir):
  raw_pockets.csv            every fpocket pocket, every frame (fpocket's own view)
  pockets.csv                consensus pockets: prevalence, occupancy, core/variable
  pocket_occupancy.csv       per frame: consensus pockets present / ligand-in / outside
  pocket_volume_timeseries.csv   consensus pocket id, frame, volume
  pocket_summary.txt         printed summary
  pocket_tracker.html        interactive: occupancy map + per-pocket volume-vs-frame

USAGE
  python pocket_tracker.py --top protein.top --traj protein.nc \
        --lig-resname UNL --out-dir pockets_out --cores 16
"""
import argparse
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter

import numpy as np
import mdtraj as md


def load_traj(traj_path, top_path):
    """Load a trajectory; handle Amber topologies named '.top' (cpptraj parmwrite)
    which mdtraj won't auto-detect by extension."""
    try:
        return md.load(traj_path, top=top_path)
    except (OSError, ValueError):
        return md.load(traj_path, top=md.load_prmtop(top_path))


def _resnum(r):
    m = re.search(r"(\d+)", r)
    return int(m.group(1)) if m else 0


# --------------------------------------------------------------------------- #
#  fpocket output parsing
# --------------------------------------------------------------------------- #
def _read_alpha_spheres(path):
    """Read a pocket's alpha spheres from pocketN_vert.pqr.
    Each ATOM line is one alpha sphere: cols = ATOM serial name STP resid x y z
    charge RADIUS. Returns (centers Nx3, radii N) -- the little spheres that fill
    the actual cavity (used for the strict occupancy test)."""
    xs, rr = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                p = line.split()
                try:
                    xs.append([float(p[5]), float(p[6]), float(p[7])])
                    rr.append(float(p[9]))
                except (IndexError, ValueError):
                    continue
    return (np.array(xs, float) if xs else np.zeros((0, 3)),
            np.array(rr, float) if rr else np.zeros((0,)))


def _read_atm(path):
    """Return (coords Nx3, atom_serials). fpocket preserves the input PDB serials,
    so residues are resolved later by mapping serial -> original topology."""
    coords, serials = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                try:
                    x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                    s = int(line[6:11])
                except ValueError:
                    continue
                coords.append([x, y, z]); serials.append(s)
    return (np.array(coords, float) if coords else np.zeros((0, 3))), serials


def parse_fpocket_out(out_dir):
    """Return list of pockets: dict(center[3], volume, radius, serials[list])."""
    infos = glob.glob(os.path.join(out_dir, "*_info.txt"))
    volumes = {}
    if infos:
        cur = None
        for line in open(infos[0]):
            s = line.strip()
            m = re.match(r"Pocket\s+(\d+)", s)
            if m:
                cur = int(m.group(1))
            elif cur is not None and s.startswith("Volume"):
                try:
                    volumes[cur] = float(s.split(":")[1])
                except (IndexError, ValueError):
                    pass
    pdir = os.path.join(out_dir, "pockets")
    verts = sorted(glob.glob(os.path.join(pdir, "pocket*_vert.pqr")),
                   key=lambda p: int(re.search(r"pocket(\d+)_vert", p).group(1)))
    pockets = []
    for v in verts:
        i = int(re.search(r"pocket(\d+)_vert", v).group(1))
        acenters, aradii = _read_alpha_spheres(v)
        if len(acenters) == 0:
            continue
        center = acenters.mean(axis=0)
        atm = os.path.join(pdir, f"pocket{i}_atm.pdb")
        acoords, aserials = (_read_atm(atm) if os.path.isfile(atm)
                             else (np.zeros((0, 3)), []))
        radius = (float(np.linalg.norm(acoords - center, axis=1).max())
                  if len(acoords) else 0.0)
        pockets.append(dict(center=center.tolist(), volume=volumes.get(i, 0.0),
                            radius=radius, serials=aserials,
                            alpha_centers=acenters.tolist(),
                            alpha_radii=aradii.tolist()))
    return pockets


# --------------------------------------------------------------------------- #
#  PASS 1 worker (module level -> picklable)
# --------------------------------------------------------------------------- #
def _process_chunk(args):
    (frame_ids, traj_path, top_path, prot_idx, lig_idx, fpocket_bin, serial_res,
     alpha_tol) = args
    traj = load_traj(traj_path, top_path)
    tmp = tempfile.mkdtemp(prefix="fpocket_")
    out = {}
    try:
        for fi in frame_ids:
            pdb = os.path.join(tmp, f"f{fi}.pdb")
            traj[fi].atom_slice(prot_idx).save_pdb(pdb)              # protein only
            subprocess.run([fpocket_bin, "-f", pdb],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           cwd=tmp)
            odir = os.path.join(tmp, f"f{fi}_out")
            pockets = parse_fpocket_out(odir) if os.path.isdir(odir) else []
            lig_xyz = traj.xyz[fi, lig_idx, :] * 10.0               # nm -> Angstrom
            keep = []
            for pk in pockets:
                # STRICT occupancy: a ligand atom must fall inside one of the
                # pocket's actual alpha spheres (dist to an alpha-sphere center
                # <= that sphere's radius + alpha_tol), not merely inside a big
                # sphere around the pocket center.
                ac = np.array(pk["alpha_centers"]); ar = np.array(pk["alpha_radii"])
                if len(lig_xyz) and len(ac):
                    d = np.linalg.norm(lig_xyz[:, None, :] - ac[None, :, :], axis=2)
                    occ = bool((d <= (ar[None, :] + alpha_tol)).any())
                else:
                    occ = False
                residues = sorted({serial_res[s] for s in pk["serials"]
                                   if s in serial_res}, key=_resnum)
                keep.append(dict(center=pk["center"], volume=pk["volume"],
                                 radius=pk["radius"], residues=residues,
                                 occupied=occ))
            out[fi] = keep
            shutil.rmtree(odir, ignore_errors=True)
            os.remove(pdb)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return out


# --------------------------------------------------------------------------- #
#  PASS 2  consensus consolidation by residue overlap
# --------------------------------------------------------------------------- #
def consolidate(per_frame, frames, jac_thresh):
    """Cluster all per-frame pockets into consensus pockets by residue Jaccard vs
    a running CORE set (residues in >=50% of the group's members)."""
    groups = []   # dict(count, freq Counter, members[list], core set)
    for f in frames:
        for pk in per_frame.get(f, []):
            rs = set(pk["residues"])
            if not rs:
                continue
            best, bestj = -1, 0.0
            for gi, g in enumerate(groups):
                core = g["core"]
                u = len(rs | core)
                jac = len(rs & core) / u if u else 0.0
                if jac > bestj:
                    best, bestj = gi, jac
            if best >= 0 and bestj >= jac_thresh:
                g = groups[best]
            else:
                g = dict(count=0, freq=Counter(), members=[], core=set())
                groups.append(g)
            g["count"] += 1
            g["freq"].update(rs)
            g["members"].append(dict(frame=f, vol=pk["volume"], radius=pk["radius"],
                                     occ=pk["occupied"]))
            c = g["count"]
            g["core"] = {r for r, n in g["freq"].items() if n / c >= 0.5} or set(g["freq"])
    return groups


# --------------------------------------------------------------------------- #
#  main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(
        description="Two-pass fpocket pocket detection + ligand occupancy.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--top", required=True, help="topology (protein+ligand)")
    ap.add_argument("--traj", required=True, help="trajectory (protein.nc)")
    ap.add_argument("--lig-resname", default="UNL", help="ligand residue name")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--cores", type=int, default=4, help="frames processed concurrently")
    ap.add_argument("--stride", type=int, default=1, help="use every Nth frame")
    ap.add_argument("--match-jaccard", type=float, default=0.5,
                    help="min residue-set Jaccard to merge per-frame pockets into "
                         "the same consensus pocket")
    ap.add_argument("--alpha-tol", type=float, default=0.0,
                    help="tolerance (A) added to each alpha-sphere radius in the "
                         "strict occupancy test; 0 = ligand atom must be inside an "
                         "alpha sphere")
    ap.add_argument("--fpocket", default="fpocket", help="path to fpocket binary")
    ap.add_argument("--frame-offset", type=int, default=1,
                    help="reported frame base (1 = cpptraj 1-based, matches "
                         "frame_vs_cluster.txt)")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    print(f"Loading {args.traj}")
    traj = load_traj(args.traj, args.top)
    top = traj.topology
    lig_idx = top.select(f"resname {args.lig_resname}")
    prot_idx = top.select("protein")
    if len(lig_idx) == 0:
        sys.exit(f"ERROR: no ligand atoms (resname {args.lig_resname})")
    if len(prot_idx) == 0:
        sys.exit("ERROR: no protein atoms selected")

    # protein-PDB atom serial (1..N, fpocket order) -> 1-based residue label
    res_label, order = {}, 0
    for ai in prot_idx:
        res = top.atom(int(ai)).residue
        if res.index not in res_label:
            order += 1
            res_label[res.index] = f"{res.name}{order}"
    serial_res = {s: res_label[top.atom(int(ai)).residue.index]
                  for s, ai in enumerate(prot_idx, start=1)}

    frames = list(range(0, traj.n_frames, args.stride))
    off = args.frame_offset
    print(f"  {traj.n_frames} frames, using {len(frames)} (stride {args.stride}); "
          f"ligand {len(lig_idx)} atoms, protein {len(prot_idx)} atoms; cores {args.cores}")

    # ---- PASS 1: fpocket per frame ----
    ncores = max(1, args.cores)
    chunks = [c for c in (frames[i::ncores] for i in range(ncores)) if c]
    work = [(c, args.traj, args.top, prot_idx, lig_idx, args.fpocket, serial_res,
             args.alpha_tol) for c in chunks]
    import multiprocessing as mp
    per_frame = {}
    if ncores == 1:
        for w in work:
            per_frame.update(_process_chunk(w))
    else:
        with mp.Pool(len(work)) as pool:
            for res in pool.imap_unordered(_process_chunk, work):
                per_frame.update(res)
    print(f"  PASS 1 done: fpocket on {len(per_frame)} frames")

    # raw fpocket output (before consolidation)
    with open(os.path.join(args.out_dir, "raw_pockets.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "fpocket_rank", "volume_A3", "radius_A", "n_residues",
                    "ligand_inside", "residues"])
        for f in frames:
            for j, pk in enumerate(per_frame.get(f, []), start=1):
                w.writerow([f + off, j, round(pk["volume"], 2), round(pk["radius"], 2),
                            len(pk["residues"]), "yes" if pk["occupied"] else "no",
                            ";".join(pk["residues"])])

    # ---- PASS 2: consolidate ----
    groups = consolidate(per_frame, frames, args.match_jaccard)
    for g in groups:
        g["present"] = sorted({m["frame"] for m in g["members"]})
        g["occupied"] = sorted({m["frame"] for m in g["members"] if m["occ"]})
        g["volumes"] = [m["vol"] for m in g["members"]]
    # rank by prevalence (then mean volume); id 0 = most prevalent
    groups.sort(key=lambda g: (len(g["present"]), float(np.mean(g["volumes"]))),
                reverse=True)
    print(f"  PASS 2 done: {len(groups)} consensus pockets")

    nfr = len(frames)
    for g in groups:
        c = g["count"]
        g["core_res"] = sorted((r for r, n in g["freq"].items() if n / c >= 0.5),
                               key=_resnum)
        g["var_res"] = sorted((r for r, n in g["freq"].items() if n / c < 0.5),
                              key=_resnum)

    # ---- consensus pockets CSV ----
    with open(os.path.join(args.out_dir, "pockets.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pocket_id", "frames_present", "%_present", "frames_ligand_in",
                    "%_ligand_in", "mean_volume_A3", "min_volume_A3", "max_volume_A3",
                    "n_core_res", "core_residues", "variable_residues"])
        for gid, g in enumerate(groups):
            w.writerow([gid + 1, len(g["present"]), round(100*len(g["present"])/nfr, 1),
                        len(g["occupied"]), round(100*len(g["occupied"])/nfr, 1),
                        round(float(np.mean(g["volumes"])), 1),
                        round(float(np.min(g["volumes"])), 1),
                        round(float(np.max(g["volumes"])), 1),
                        len(g["core_res"]), ";".join(g["core_res"]),
                        ";".join(g["var_res"])])

    # ---- per-frame occupancy CSV ----
    present_by_frame = {f: set() for f in frames}
    occ_by_frame = {f: set() for f in frames}
    for gid, g in enumerate(groups):
        for f in g["present"]:
            present_by_frame[f].add(gid)
        for f in g["occupied"]:
            occ_by_frame[f].add(gid)
    with open(os.path.join(args.out_dir, "pocket_occupancy.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "pockets_present", "pockets_ligand_in", "outside"])
        for f in frames:
            pres = sorted(present_by_frame[f]); occ = sorted(occ_by_frame[f])
            w.writerow([f + off, ";".join(str(x + 1) for x in pres),
                        ";".join(str(x + 1) for x in occ),
                        "yes" if not occ else "no"])

    # ---- volume time-series CSV ----
    with open(os.path.join(args.out_dir, "pocket_volume_timeseries.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pocket_id", "frame", "volume_A3"])
        for gid, g in enumerate(groups):
            byf = {}
            for m in g["members"]:
                byf.setdefault(m["frame"], []).append(m["vol"])
            for f in sorted(byf):
                w.writerow([gid + 1, f + off, round(float(np.mean(byf[f])), 1)])

    # ---- summary ----
    n_occ_frames = sum(1 for f in frames if occ_by_frame[f])
    lines = [f"Pocket tracking summary",
             f"  trajectory : {args.traj}",
             f"  frames used: {nfr} (stride {args.stride})",
             f"  raw fpocket pockets (all frames): "
             f"{sum(len(v) for v in per_frame.values())}",
             f"  consensus pockets: {len(groups)}",
             f"  frames ligand inside >=1 pocket: {n_occ_frames} "
             f"({100*n_occ_frames/nfr:.1f}%)",
             f"  frames ligand OUTSIDE all pockets: {nfr-n_occ_frames} "
             f"({100*(nfr-n_occ_frames)/nfr:.1f}%)  (e.g. ligand on the surface)", "",
             f"  consensus pockets (id ranked by prevalence):"]
    for gid, g in enumerate(groups):
        lines.append(f"    pocket {gid + 1:>3}: present {100*len(g['present'])/nfr:5.1f}%  "
                     f"ligand-in {100*len(g['occupied'])/nfr:5.1f}%  "
                     f"vol {np.mean(g['volumes']):6.1f} A^3 "
                     f"({np.min(g['volumes']):.1f}-{np.max(g['volumes']):.1f})  "
                     f"core {';'.join(g['core_res'][:8])}")
    summary = "\n".join(lines)
    open(os.path.join(args.out_dir, "pocket_summary.txt"), "w").write(summary + "\n")
    print("\n" + summary)

    # ---- interactive HTML ----
    try:
        write_html(groups, present_by_frame, occ_by_frame, frames, off, nfr,
                   os.path.join(args.out_dir, "pocket_tracker.html"))
        html_msg = os.path.join(args.out_dir, "pocket_tracker.html")
    except Exception as e:
        html_msg = f"(HTML skipped: {e})"
    print(f"\nWrote outputs in {args.out_dir}\n  {html_msg}")


# --------------------------------------------------------------------------- #
#  interactive HTML
# --------------------------------------------------------------------------- #
def write_html(groups, present_by_frame, occ_by_frame, frames, off, nfr, out_path):
    import plotly
    pockets = []
    for gid, g in enumerate(groups):
        pockets.append(dict(
            id=gid + 1, present=[f + off for f in g["present"]],
            occupied=[f + off for f in g["occupied"]],
            pct_present=round(100*len(g["present"])/nfr, 1),
            pct_occ=round(100*len(g["occupied"])/nfr, 1),
            mean_vol=round(float(np.mean(g["volumes"])), 1),
            min_vol=round(float(np.min(g["volumes"])), 1),
            max_vol=round(float(np.max(g["volumes"])), 1),
            core=g["core_res"], var=g["var_res"]))
    outside = [f + off for f in frames if not occ_by_frame[f]]
    data = dict(pockets=pockets, outside=outside, n_pockets=len(groups),
                fmin=(min(frames) + off), fmax=(max(frames) + off))
    html = _HTML.replace("/*__PLOTLYJS__*/", plotly.offline.get_plotlyjs())
    html = html.replace("/*__DATA__*/", json.dumps(data))
    open(out_path, "w").write(html)


_HTML = r"""<!doctype html><html><head><meta charset="utf-8"><title>Pocket tracker</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{position:sticky;top:0;background:#f7f7f7;
 border-bottom:1px solid #ccc;padding:10px 14px;z-index:10;} #c input{padding:4px 6px;}
 #c label{margin-right:14px;} #hint{color:#666;font-size:12px;margin-top:6px;}
 button{padding:4px 10px;cursor:pointer;}
 #det{font-size:13px;margin:8px 14px;white-space:pre-wrap;max-height:220px;overflow:auto;}
 .row{margin-bottom:6px;} select{padding:3px 5px;} .k{color:#555;}
 #allres table{border-collapse:collapse;font-size:12px;} #allres td,#allres th{border:1px solid #bbb;padding:3px 6px;vertical-align:top;}
</style><script>/*__PLOTLYJS__*/</script></head><body>
<div id="c">
 <div class="row">
  <label><input type="checkbox" id="cbPockets" checked> Pockets (black dots = pocket present)</label>
  <label><input type="checkbox" id="cbLigand" checked> Ligand (coloured = ligand inside)</label>
 </div>
 <div class="row">
  <label>Frame #: <input id="ff" type="text" size="12" placeholder="e.g. 1500,1600 or 200-400"></label>
  <label><input type="checkbox" id="cbIsolate"> isolate (show only these frames)</label>
  <label>Pocket #: <input id="fp" type="text" size="10" placeholder="e.g. 2,5 or 2-7"></label>
 </div>
 <div class="row">
  <span class="k">Volume filter:</span>
  <select id="vmetric"><option value="mean">mean</option><option value="min">min</option><option value="max">max</option></select>
  <input id="v1" type="text" size="6" placeholder="min"> <input id="v2" type="text" size="6" placeholder="max">
  <span class="k" style="font-size:12px;">A^3</span>
  &nbsp;&nbsp; <span class="k">Ligand-in % filter:</span>
  <input id="l1" type="text" size="6" placeholder="min"> <input id="l2" type="text" size="6" placeholder="max">
  <span class="k" style="font-size:12px;">%</span>
 </div>
 <div class="row">
  <label>Residue search: <input id="resq" type="text" size="20" placeholder="e.g. LYS29, 84, HIS"></label>
  <button onclick="searchRes()">Search residues</button>
  <label><input type="checkbox" id="cbFrameInfo"> show per-frame details (at bottom)</label>
 </div>
 <div class="row">
  <button onclick="draw()">Show</button><button onclick="reset()">Reset</button>
  <button onclick="toggleRes()">Show/hide all pocket residues</button>
 </div>
 <div id="hint">x = frame, y = consensus pocket (id 1 = most prevalent). Black dot =
  pocket present that frame; coloured bold tick = ligand inside it; bottom "outside"
  row = ligand in no pocket. All boxes are filters: frame/pocket accept mixed lists
  and ranges (e.g. 2-4, 5, 6-34); volume &amp; ligand-in % use min/max boxes (min
  only = &ge;, max only = &le;, both = within, empty = all). Volume &amp; pocket
  selection hide the outside row; ligand-in % keeps it. Selection result,
  residue-search output and per-frame details appear below the plot.</div>
</div><div id="plot"></div>
<div id="results" style="margin:10px 14px;font-size:13px;white-space:pre-wrap;"></div>
<div id="ressearch" style="margin:10px 14px;font-size:13px;white-space:pre-wrap;color:#333;"></div>
<div id="allres" style="display:none;margin:10px 14px;"></div>
<div id="frameinfo" style="margin:10px 14px;font-size:13px;white-space:pre-wrap;max-height:320px;overflow:auto;color:#333;"></div>
<script>
const DATA=/*__DATA__*/;
const LIGCOLOR="#1f77b4";        // distinct colour for ligand-inside marks
function ranges(s){                 // "2,5 7-9" -> [2,5,7,8,9]
 const out=[];
 s.split(/[,\s]+/).forEach(t=>{t=t.trim(); if(!t) return;
   const m=t.match(/^(\d+)-(\d+)$/);
   if(m){let a=+m[1],b=+m[2];for(let i=Math.min(a,b);i<=Math.max(a,b);i++)out.push(i);}
   else{const n=Number(t); if(!isNaN(n))out.push(n);}});
 return out;
}
function runs(arr){                 // sorted-unique -> [[a,b],...] contiguous runs
 const r=[]; if(!arr.length) return r;
 let s=arr[0],p=arr[0];
 for(let i=1;i<arr.length;i++){ if(arr[i]===p+1){p=arr[i];} else {r.push([s,p]);s=arr[i];p=arr[i];} }
 r.push([s,p]); return r;
}
function resName(r){const m=r.match(/^([A-Za-z]+)/);return m?m[1].toUpperCase():"";}
function resNum(r){const m=r.match(/(\d+)/);return m?m[1]:"";}
function resMatch(r,tok){const R=r.toUpperCase();
 if(R===tok) return true;                       // exact label e.g. LYS29
 if(/^\d+$/.test(tok)) return resNum(r)===tok;   // number only e.g. 29
 if(/^[A-Z]+$/.test(tok)) return resName(r)===tok; // name only e.g. LYS
 return false;}
function searchRes(){
 const q=document.getElementById("resq").value.split(/[,\s]+/).map(t=>t.trim().toUpperCase()).filter(t=>t.length);
 const el=document.getElementById("ressearch");
 if(!q.length){el.textContent="(enter residue name/number, e.g. LYS29, 84, HIS)";return;}
 let out="";
 q.forEach(tok=>{
   const inCore=[],inVar=[];
   DATA.pockets.forEach(p=>{
     if(p.core.some(r=>resMatch(r,tok))) inCore.push(p.id);
     if(p.var.some(r=>resMatch(r,tok)))  inVar.push(p.id);
   });
   out+="Residue "+tok+":\n  CORE in pockets:       "+(inCore.join(", ")||"none")+
        "\n  ADDITIONAL in pockets: "+(inVar.join(", ")||"none")+"\n\n";
 });
 el.textContent=out;
}
function num(id){const v=parseFloat(document.getElementById(id).value);return isNaN(v)?null:v;}
function rangePass(v,lo,hi){if(lo===null&&hi===null)return true;
 if(lo!==null&&v<lo)return false; if(hi!==null&&v>hi)return false; return true;}
function volActive(){return num("v1")!==null||num("v2")!==null;}
function ligActive(){return num("l1")!==null||num("l2")!==null;}
function volPass(p){const m=document.getElementById("vmetric").value;
 const v=(m==="min")?p.min_vol:(m==="max")?p.max_vol:p.mean_vol;
 return rangePass(v,num("v1"),num("v2"));}
function ligPass(p){return rangePass(p.pct_occ,num("l1"),num("l2"));}
function draw(){
 const psel=ranges(document.getElementById("fp").value);
 const fsel=ranges(document.getElementById("ff").value);
 const showP=document.getElementById("cbPockets").checked;
 const showL=document.getElementById("cbLigand").checked;
 const isolate=document.getElementById("cbIsolate").checked && fsel.length>0;
 const fset=new Set(fsel);
 const fu=[...fset].sort((a,b)=>a-b);          // sorted, de-duplicated frames
 const fok=(f)=>!isolate||fset.has(f);
 let pockets=DATA.pockets.filter(p=>(!psel.length||psel.includes(p.id))&&volPass(p)&&ligPass(p));
 const gx=[],gy=[],ox=[],oy=[],ot=[];
 pockets.forEach(p=>{
   if(showP) p.present.forEach(f=>{if(fok(f)){gx.push(f);gy.push(p.id);}});
   if(showL) p.occupied.forEach(f=>{if(fok(f)){ox.push(f);oy.push(p.id);ot.push("frame "+f+" | pocket "+p.id);}});
 });
 const traces=[];
 if(showP) traces.push({x:gx,y:gy,mode:"markers",type:"scatter",name:"pocket present",
   hoverinfo:"skip",marker:{symbol:"circle",size:3,color:"#000000"}});
 // outside row: shown only when NOT subsetting pockets by pocket-# or volume;
 // ligand-in % filter keeps it visible.
 const showOutside=showL && psel.length===0 && !volActive();
 if(showL){
   traces.push({x:ox,y:oy,text:ot,mode:"markers",type:"scatter",name:"ligand inside",
     hoverinfo:"text",marker:{symbol:"line-ns",size:13,color:LIGCOLOR,line:{width:3,color:LIGCOLOR}}});
   if(showOutside){
     const outx=DATA.outside.filter(fok);
     traces.push({x:outx,y:outx.map(()=>0),mode:"markers",type:"scatter",
       showlegend:false,hoverinfo:"x",
       marker:{symbol:"line-ns",size:11,color:LIGCOLOR,line:{width:3,color:LIGCOLOR}}});
   }
 }
 // highlight ONLY the selected frames: shade each contiguous run separately
 // (a single frame -> dashed line). So "4-30, 60, 4000-4300" gives 3 highlights,
 // not one band spanning 4..4300.
 const shapes=[];
 runs(fu).forEach(([a,b])=>{
   if(a===b) shapes.push({type:"line",x0:a,x1:a,y0:-0.5,y1:DATA.n_pockets+0.5,
     line:{color:"#111",width:1,dash:"dot"}});
   else shapes.push({type:"rect",x0:a,x1:b,y0:-0.5,y1:DATA.n_pockets+0.5,
     fillcolor:"rgba(0,0,0,0.08)",line:{width:0}});
 });
 const yv=pockets.map(p=>p.id); const yt=pockets.map(p=>"pocket "+p.id);
 if(showOutside){yv.push(0);yt.push("outside");}
 const xr=isolate?[fu[0]-2,fu[fu.length-1]+2]:[DATA.fmin-1,DATA.fmax+1];
 Plotly.react("plot",traces,{title:"Ligand occupancy ("+DATA.n_pockets+" consensus pockets, id 1 = most prevalent)",
   xaxis:{title:"Frame",range:xr},
   yaxis:{tickvals:yv,ticktext:yt,tickfont:{size:10}},
   height:Math.max(300,20*(pockets.length+2)+160),hovermode:"closest",shapes:shapes,
   margin:{l:120,r:20,t:50,b:45}},{responsive:true});
 // ---- selection result (always, below plot) ----
 const ids=pockets.map(p=>p.id);
 let res="Selection result -> "+ids.length+" pocket(s) shown: "+(ids.join(", ")||"none")+
   "   |   outside row: "+(showOutside?"shown":"hidden");
 psel.forEach(pid=>{const p=DATA.pockets.find(x=>x.id===pid); if(p)
   res+="\n\nPocket "+pid+": present "+p.pct_present+"%, ligand-in "+p.pct_occ+"%, vol mean "+
     p.mean_vol+" ("+p.min_vol+"-"+p.max_vol+") A^3\n  core: "+p.core.join(", ")+
     "\n  additional: "+(p.var.join(", ")||"none");});
 document.getElementById("results").textContent=res;
 // ---- per-frame details (only if requested; at the bottom) ----
 const fi=document.getElementById("frameinfo");
 if(document.getElementById("cbFrameInfo").checked && fu.length){
   let t="Per-frame details ("+fu.length+" frame(s)):\n";
   fu.forEach(f=>{
     const inp=DATA.pockets.filter(p=>p.present.includes(f)).map(p=>p.id);
     const ino=DATA.pockets.filter(p=>p.occupied.includes(f)).map(p=>p.id);
     t+="Frame "+f+": pockets present ["+inp.join(",")+"]; ligand inside ["+(ino.join(",")||"none")+"]\n";
   });
   fi.textContent=t;
 } else { fi.textContent=""; }
}
function toggleRes(){
 const d=document.getElementById("allres");
 if(d.style.display==="none"){
   let h="<table><tr><th>pocket</th><th>%present</th><th>%lig-in</th><th>vol mean (min-max)</th><th>core residues</th><th>variable residues</th></tr>";
   DATA.pockets.forEach(p=>{h+="<tr><td>"+p.id+"</td><td>"+p.pct_present+"</td><td>"+p.pct_occ+
     "</td><td>"+p.mean_vol+" ("+p.min_vol+"-"+p.max_vol+")</td><td>"+p.core.join(", ")+
     "</td><td>"+(p.var.join(", ")||"-")+"</td></tr>";});
   d.innerHTML=h+"</table>"; d.style.display="block";
 } else { d.style.display="none"; }
}
function reset(){["ff","fp","v1","v2","l1","l2","resq"].forEach(id=>document.getElementById(id).value="");
 document.getElementById("cbIsolate").checked=false;document.getElementById("cbFrameInfo").checked=false;
 document.getElementById("cbPockets").checked=true;document.getElementById("cbLigand").checked=true;
 document.getElementById("ressearch").textContent="";draw();}
["ff","fp","v1","v2","l1","l2"].forEach(id=>document.getElementById(id).addEventListener("keydown",e=>{if(e.key==="Enter")draw();}));
document.getElementById("resq").addEventListener("keydown",e=>{if(e.key==="Enter")searchRes();});
["cbPockets","cbLigand","cbIsolate","vmetric","cbFrameInfo"].forEach(id=>document.getElementById(id).addEventListener("change",draw));
draw();
</script></body></html>
"""


if __name__ == "__main__":
    main()
