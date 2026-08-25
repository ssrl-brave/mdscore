#!/usr/bin/env python
"""
identify_binding_pockets.py  --  identify binding pocket(s) from aligned docked poses.

STEPS:
  1. fpocket on the aligned apo protein.pdb -> all cavities (each with its
     neighboring/lining residues, straight from fpocket, no filtering).
  2. Load the aligned docked ligand poses (one per system).
  3. OCCUPANCY (any-atom): a pose is "in" a pocket if ANY ligand atom lies inside
     that pocket's alpha spheres. A pose can be in SEVERAL pockets at once -> all
     are reported.
  4. Per pocket: how many / which systems have an atom inside -> ranks the
     ligand-preferred pockets.
  5. DBSCAN on the pose centres -> confirms the ligand cluster(s); flags cavities
     with no ligands (possible allosteric/untested sites).

INPUT (portable):
  <inliers>/protein.pdb            aligned reference receptor (residues 1..N)
  <inliers>/ligands/*_ligand.pdb   aligned docked poses (one per system)

OUTPUT (in --out-dir, default = <inliers>/binding_pocket_analysis/):
  protein_out/            fpocket's own raw output (reused if present)
  pockets_summary.csv     per pocket: volume, #poses in, %, dbscan cluster,
                          all neighboring residues
  systems_in_pockets.csv  per system: which pocket(s) it sits in
  dbscan_clusters.csv     per cluster: size, dominant cavity
  binding_pockets.txt     human-readable summary
  binding_pockets.html    interactive: occupancy bar + pocket/residue/system tables

USAGE
  conda activate mdpipe
  python identify_binding_pockets.py --inliers-dir /data/mansur/mac1_boltz_inliers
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

import numpy as np


# --------------------------------------------------------------------------- #
#  PDB / fpocket parsing
# --------------------------------------------------------------------------- #
def read_atoms(path, records=("ATOM",)):
    xs, res, rn = [], [], []
    with open(path) as fh:
        for line in fh:
            if line[:6].strip() in records:
                try:
                    x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                    seq = int(line[22:26])
                except ValueError:
                    continue
                xs.append([x, y, z]); res.append(seq); rn.append(line[17:20].strip())
    return (np.array(xs, float) if xs else np.zeros((0, 3)),
            np.array(res, int), rn)


def read_alpha(path):
    xs, rr = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                p = line.split()
                try:
                    xs.append([float(p[5]), float(p[6]), float(p[7])]); rr.append(float(p[9]))
                except (IndexError, ValueError):
                    continue
    return (np.array(xs, float) if xs else np.zeros((0, 3)),
            np.array(rr, float) if rr else np.zeros((0,)))


def run_fpocket(protein_pdb, out_dir, fpocket_bin):
    """Run fpocket inside out_dir (on a copy of protein.pdb) so its protein_out
    lands in our output folder. Reuse if already present."""
    local = os.path.join(out_dir, "protein.pdb")
    fp_out = os.path.join(out_dir, "protein_out")
    if not os.path.isdir(fp_out):
        shutil.copy(protein_pdb, local)
        subprocess.run([fpocket_bin, "-f", "protein.pdb"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=out_dir)
    return fp_out


def parse_cavities(out_dir):
    infos = glob.glob(os.path.join(out_dir, "*_info.txt"))
    vol = {}
    if infos:
        cur = None
        for line in open(infos[0]):
            s = line.strip()
            m = re.match(r"Pocket\s+(\d+)", s)
            if m:
                cur = int(m.group(1))
            elif cur is not None and s.startswith("Volume") and "score" not in s and ":" in s:
                try:
                    vol[cur] = float(s.split(":")[1])
                except (IndexError, ValueError):
                    pass
    pdir = os.path.join(out_dir, "pockets")
    verts = sorted(glob.glob(os.path.join(pdir, "pocket*_vert.pqr")),
                   key=lambda p: int(re.search(r"pocket(\d+)_vert", p).group(1)))
    cavities = []
    for v in verts:
        i = int(re.search(r"pocket(\d+)_vert", v).group(1))
        ac, ar = read_alpha(v)
        if len(ac) == 0:
            continue
        atm = os.path.join(pdir, f"pocket{i}_atm.pdb")
        _, ares, arn = (read_atoms(atm, ("ATOM", "HETATM")) if os.path.isfile(atm)
                        else (None, np.zeros((0,), int), []))
        rmap = {}
        for s, n in zip(ares, arn):
            rmap.setdefault(int(s), n)
        lining = sorted(rmap)
        cavities.append(dict(fp_id=i, volume=round(vol.get(i, 0.0), 1),
                             center=ac.mean(axis=0), ac=ac, ar=ar,
                             lining=lining, rname=rmap))
    return cavities


# --------------------------------------------------------------------------- #
#  main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(
        description="Identify binding pocket(s): fpocket cavities + any-atom pose occupancy + DBSCAN.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--inliers-dir", required=True)
    ap.add_argument("--alpha-tol", type=float, default=0.0,
                    help="tolerance added to alpha-sphere radius in the occupancy test")
    ap.add_argument("--dbscan-eps", type=float, default=6.0,
                    help="DBSCAN neighbourhood radius (A) on pose centres")
    ap.add_argument("--dbscan-min", type=int, default=5, help="DBSCAN min_samples")
    ap.add_argument("--protein", default=None)
    ap.add_argument("--ligands", default=None)
    ap.add_argument("--out-dir", default=None,
                    help="default = <inliers>/binding_pocket_analysis")
    ap.add_argument("--fpocket", default="fpocket")
    args = ap.parse_args()

    prot = args.protein or os.path.join(args.inliers_dir, "protein.pdb")
    ligdir = args.ligands or os.path.join(args.inliers_dir, "ligands")
    out_dir = args.out_dir or os.path.join(args.inliers_dir, "binding_pocket_analysis")
    os.makedirs(out_dir, exist_ok=True)
    if not os.path.isfile(prot):
        sys.exit(f"ERROR: {prot} not found")

    # residue label map from the full protein
    _, Pres, Prn = read_atoms(prot, ("ATOM",))
    resname = {}
    for s, n in zip(Pres, Prn):
        resname.setdefault(int(s), n)

    def rlabel(fp_rmap, r):
        return f"{fp_rmap.get(r, resname.get(r, 'UNK'))}{r}"

    # 1. fpocket cavities
    fp_out = run_fpocket(prot, out_dir, args.fpocket)
    cavities = parse_cavities(fp_out)
    print(f"fpocket: {len(cavities)} cavities on {prot}")

    # 2. poses
    lig_files = sorted(glob.glob(os.path.join(ligdir, "*.pdb")),
                       key=lambda p: os.path.basename(p).lower())
    if not lig_files:
        sys.exit(f"ERROR: no poses in {ligdir}")
    poses = []
    for lf in lig_files:
        L, _, _ = read_atoms(lf, ("HETATM",))
        if len(L) == 0:
            L, _, _ = read_atoms(lf, ("ATOM",))
        if len(L) == 0:
            continue
        name = re.sub(r"(_ligand)?\.pdb$", "", os.path.basename(lf))
        poses.append(dict(name=name, xyz=L, com=L.mean(axis=0)))
    npose = len(poses)
    print(f"poses: {npose}")

    # 3. occupancy (any ligand atom inside a cavity's alpha spheres; multi-pocket)
    for c in cavities:
        occ = []
        for pi, p in enumerate(poses):
            d = np.linalg.norm(p["xyz"][:, None, :] - c["ac"][None, :, :], axis=2)
            if (d <= (c["ar"][None, :] + args.alpha_tol)).any():
                occ.append(pi)
        c["occ"] = occ

    # 5. DBSCAN on pose centres
    from sklearn.cluster import DBSCAN
    coms = np.array([p["com"] for p in poses])
    labels = DBSCAN(eps=args.dbscan_eps, min_samples=args.dbscan_min).fit_predict(coms)
    for p, lb in zip(poses, labels):
        p["cluster"] = int(lb)
    clusters = {}
    for lb in sorted(set(int(x) for x in labels)):
        if lb == -1:
            continue
        idx = [i for i, x in enumerate(labels) if int(x) == lb]
        clusters[lb] = dict(size=len(idx), members=idx)
    for lb, cl in clusters.items():
        best, bestn = None, 0
        for c in cavities:
            n = len(set(c["occ"]) & set(cl["members"]))
            if n > bestn:
                best, bestn = c["fp_id"], n
        cl["cavity_fpid"] = best
        cl["cavity_overlap"] = bestn
    for c in cavities:
        cc = {}
        for pi in c["occ"]:
            lb = poses[pi]["cluster"]
            if lb != -1:
                cc[lb] = cc.get(lb, 0) + 1
        c["cluster"] = (max(cc, key=cc.get) if cc else None)

    # per-pose pocket membership (a pose can be in several pockets)
    pose_pockets = {pi: [] for pi in range(npose)}
    for c in cavities:
        for pi in c["occ"]:
            pose_pockets[pi].append(c["fp_id"])

    cavities.sort(key=lambda c: len(c["occ"]), reverse=True)
    n_noise = int((labels == -1).sum())

    # ---- CSV: pockets ----
    csv_path = os.path.join(out_dir, "pockets_summary.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "fpocket_id", "volume_A3", "n_poses_in", "pct_poses_in",
                    "dbscan_cluster", "n_residues", "neighboring_residues"])
        for rank, c in enumerate(cavities, 1):
            w.writerow([rank, c["fp_id"], c["volume"], len(c["occ"]),
                        round(100*len(c["occ"])/npose, 1),
                        "" if c["cluster"] is None else c["cluster"],
                        len(c["lining"]),
                        ";".join(rlabel(c["rname"], r) for r in c["lining"])])
    print(f"wrote {csv_path}")

    # ---- CSV: systems -> pockets ----
    scsv = os.path.join(out_dir, "systems_in_pockets.csv")
    with open(scsv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "n_pockets", "pockets_fpocket_ids"])
        for pi, p in enumerate(poses):
            pk = sorted(pose_pockets[pi])
            w.writerow([p["name"], len(pk), ";".join(map(str, pk))])
    print(f"wrote {scsv}")

    # ---- CSV: dbscan ----
    dcsv = os.path.join(out_dir, "dbscan_clusters.csv")
    with open(dcsv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cluster", "n_poses", "dominant_cavity_fpocket_id",
                    "poses_in_that_cavity", "note"])
        for lb, cl in sorted(clusters.items()):
            note = ("ligand cluster with NO fpocket cavity (surface/induced)"
                    if cl["cavity_overlap"] == 0 else "")
            w.writerow([lb, cl["size"],
                        "" if cl["cavity_fpid"] is None else cl["cavity_fpid"],
                        cl["cavity_overlap"], note])
    print(f"wrote {dcsv}  ({len(clusters)} clusters, {n_noise} unclustered)")

    # ---- text summary ----
    lines = ["Binding-pocket identification summary",
             f"  protein : {prot}",
             f"  poses   : {npose}   fpocket cavities: {len(cavities)}   "
             f"DBSCAN clusters: {len(clusters)} (+{n_noise} unclustered)",
             "  occupancy = any ligand atom inside a pocket (a pose can be in several)",
             "", "  pockets ranked by ligand occupancy:"]
    for rank, c in enumerate(cavities, 1):
        lines.append(f"    #{rank} (fpocket {c['fp_id']}): {len(c['occ'])} poses "
                     f"({100*len(c['occ'])/npose:.1f}%)  vol {c['volume']} A^3  "
                     f"cluster {c['cluster']}  ({len(c['lining'])} residues)")
        lines.append("        " + ";".join(rlabel(c["rname"], r) for r in c["lining"]))
    txt = "\n".join(lines)
    open(os.path.join(out_dir, "binding_pockets.txt"), "w").write(txt + "\n")
    print("\n" + txt)

    # ---- HTML ----
    try:
        write_html(cavities, poses, pose_pockets, npose, rlabel,
                   os.path.join(out_dir, "binding_pockets.html"))
        print(f"\nwrote {os.path.join(out_dir, 'binding_pockets.html')}")
    except Exception as e:
        print(f"[warn] HTML skipped: {e}")


# --------------------------------------------------------------------------- #
def write_html(cavities, poses, pose_pockets, npose, rlabel, out_path):
    import plotly
    cav = []
    for rank, c in enumerate(cavities, 1):
        systems = [poses[pi]["name"] for pi in c["occ"]]
        cav.append(dict(rank=rank, fp_id=c["fp_id"], volume=c["volume"],
                        n_occ=len(c["occ"]), pct=round(100*len(c["occ"])/npose, 1),
                        cluster=c["cluster"],
                        residues=[rlabel(c["rname"], r) for r in c["lining"]],
                        systems=systems))
    data = dict(cavities=cav, npose=npose)
    html = _HTML.replace("/*__PLOTLYJS__*/", plotly.offline.get_plotlyjs())
    html = html.replace("/*__DATA__*/", json.dumps(data))
    open(out_path, "w").write(html)


_HTML = r"""<!doctype html><html><head><meta charset="utf-8"><title>Binding pockets</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{background:#f7f7f7;border-bottom:1px solid #ccc;padding:10px 14px;}
 #c label{margin-right:14px;} select{padding:3px 6px;} #hint{color:#666;font-size:12px;margin-top:6px;}
 table{border-collapse:collapse;font-size:12px;margin:10px 14px;} td,th{border:1px solid #bbb;padding:3px 6px;vertical-align:top;} th{background:#eee;}
 #sys{font-size:12px;margin:10px 14px;max-height:220px;overflow:auto;} .box{margin:10px 14px;font-size:13px;}
</style><script>/*__PLOTLYJS__*/</script></head><body>
<div id="c">
 <b>Binding-pocket identification</b> — fpocket cavities scored by docked-pose occupancy
 (any ligand atom inside a pocket; a pose can be in several).<br>
 <label>Inspect pocket: <select id="csel"></select></label>
 <div id="hint">Top bar: pockets ranked by % of poses with an atom inside (blue = has a
  DBSCAN ligand cluster; grey = empty cavity, possible allosteric site). Pick a pocket to
  see its neighboring residues and the systems sitting in it.</div>
</div>
<div id="occ"></div>
<div class="box" id="detail"></div>
<div id="sys"></div>
<div id="tbl"></div>
<script>
const DATA=/*__DATA__*/;
const cav=DATA.cavities;
Plotly.newPlot("occ",[{
  x:cav.map(c=>"fp"+c.fp_id+(c.cluster!==null?" / cl"+c.cluster:"")),
  y:cav.map(c=>c.pct), type:"bar",
  text:cav.map(c=>c.n_occ+" poses, vol "+c.volume+" A^3, "+c.residues.length+" residues"),
  hoverinfo:"text+y",
  marker:{color:cav.map(c=>c.cluster!==null?"#1f77b4":"#bbbbbb")}}],
 {title:"Pockets by ligand occupancy",xaxis:{title:"fpocket cavity"},
  yaxis:{title:"% of poses inside"},height:380,margin:{t:50,b:60}},{responsive:true});
const sel=document.getElementById("csel");
cav.forEach(c=>{const o=document.createElement("option");o.value=c.fp_id;
 o.textContent="fpocket "+c.fp_id+" (rank "+c.rank+", "+c.n_occ+" poses)";sel.appendChild(o);});
function show(){
 const c=cav.find(x=>x.fp_id==sel.value);
 document.getElementById("detail").innerHTML=
   "<b>fpocket "+c.fp_id+"</b> — volume "+c.volume+" A^3, "+c.n_occ+" poses ("+c.pct+"%), "+
   "DBSCAN cluster "+(c.cluster===null?"none":c.cluster)+
   "<br><b>Neighboring residues ("+c.residues.length+"):</b> "+c.residues.join(", ");
 document.getElementById("sys").innerHTML="<b>Systems in this pocket ("+c.systems.length+"):</b><br>"+
   (c.systems.join(", ")||"(none)");
 let h="<table><tr><th>rank</th><th>fpocket</th><th>vol A^3</th><th>% poses</th><th>DBSCAN</th><th>#res</th></tr>";
 cav.forEach(x=>{h+="<tr"+(x.fp_id==sel.value?" style='background:#fff3cd'":"")+"><td>"+x.rank+"</td><td>"+x.fp_id+
   "</td><td>"+x.volume+"</td><td>"+x.pct+"</td><td>"+(x.cluster===null?"-":x.cluster)+
   "</td><td>"+x.residues.length+"</td></tr>";});
 document.getElementById("tbl").innerHTML=h+"</table>";
}
sel.addEventListener("change",show); show();
</script></body></html>
"""


if __name__ == "__main__":
    main()
