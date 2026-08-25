#!/usr/bin/env python
"""
define_pocket.py  --  define the reference binding pocket from aligned docked poses.

Derek's inliers ("good", pocket-bound docked poses) are all aligned onto ONE
receptor. For each pose (= one system) we find the protein residues within
--cutoff (default 5 A) of ANY ligand atom. The UNION of those residues over all
systems is the reference pocket ("ligand-touching residues"). This pocket is then
used to filter ProLIF events (keep an event only if it shares a residue with it).

INPUT (portable; pass your own folder):
  <inliers>/protein.pdb        the aligned receptor (residues 1..N)
  <inliers>/ligands/*_ligand.pdb   one aligned docked ligand per system

OUTPUT (in --out-dir, default = inliers folder):
  contacts_by_system.csv   per system: assigned number, name, #residues, residues
                           + final POCKET_UNION row (all ligand-touching residues)
  pocket_residues.txt      the reference pocket residue list (the union)
  pocket_contacts.html     interactive matrix (x = residues 1..N, y = systems)

USAGE
  conda activate mdpipe
  python define_pocket.py --inliers-dir /data/mansur/mac1_boltz_inliers --cutoff 5
"""
import argparse
import csv
import glob
import json
import os
import re
import sys

import numpy as np


def parse_pdb_atoms(path, record):
    """Return (coords Nx3, resseq N, resname N) for the given record type."""
    xs, rs, rn = [], [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(record):
                try:
                    x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                    seq = int(line[22:26])
                except ValueError:
                    continue
                xs.append([x, y, z]); rs.append(seq); rn.append(line[17:20].strip())
    return (np.array(xs, float) if xs else np.zeros((0, 3)),
            np.array(rs, int), rn)


def main():
    ap = argparse.ArgumentParser(
        description="Reference pocket = protein residues within CUTOFF of aligned docked ligands.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--inliers-dir", required=True,
                    help="folder with protein.pdb and ligands/*_ligand.pdb")
    ap.add_argument("--cutoff", type=float, default=5.0, help="contact cutoff (A)")
    ap.add_argument("--protein", default=None, help="override protein.pdb path")
    ap.add_argument("--ligands", default=None, help="override ligands/ dir")
    ap.add_argument("--out-dir", default=None, help="output dir (default = inliers dir)")
    args = ap.parse_args()

    prot_pdb = args.protein or os.path.join(args.inliers_dir, "protein.pdb")
    lig_dir = args.ligands or os.path.join(args.inliers_dir, "ligands")
    out_dir = args.out_dir or args.inliers_dir
    os.makedirs(out_dir, exist_ok=True)
    if not os.path.isfile(prot_pdb):
        sys.exit(f"ERROR: {prot_pdb} not found")

    # protein atoms
    P, Pres, Prn = parse_pdb_atoms(prot_pdb, "ATOM")
    if len(P) == 0:
        sys.exit(f"ERROR: no ATOM records in {prot_pdb}")
    resname = {}                      # resseq -> resname (first seen)
    for seq, nm in zip(Pres, Prn):
        resname.setdefault(int(seq), nm)
    all_res = sorted(resname)
    label = {r: f"{resname[r]}{r}" for r in all_res}
    nmin, nmax = all_res[0], all_res[-1]

    # ligand poses -> systems (sorted alphabetically -> assigned number)
    lig_files = sorted(glob.glob(os.path.join(lig_dir, "*.pdb")))
    if not lig_files:
        sys.exit(f"ERROR: no *.pdb in {lig_dir}")

    def sysname(path):
        b = os.path.basename(path)
        b = re.sub(r"\.pdb$", "", b)
        b = re.sub(r"_ligand$", "", b)
        return b

    lig_files.sort(key=lambda p: sysname(p).lower())
    print(f"protein: {prot_pdb}  ({len(all_res)} residues {nmin}-{nmax})")
    print(f"systems: {len(lig_files)}   cutoff {args.cutoff} A")

    systems = []
    cutoff = args.cutoff
    for i, lf in enumerate(lig_files, start=1):
        L, _, _ = parse_pdb_atoms(lf, "HETATM")
        if len(L) == 0:                # some poses may store ligand as ATOM
            L, _, _ = parse_pdb_atoms(lf, "ATOM")
        contacts = []
        if len(L):
            # per protein atom: min distance to any ligand atom
            d = np.sqrt(((P[:, None, :] - L[None, :, :]) ** 2).sum(-1)).min(axis=1)
            hit = Pres[d <= cutoff]
            contacts = sorted(set(int(r) for r in hit))
        systems.append(dict(num=i, name=sysname(lf), res=contacts))

    pocket = sorted(set(r for s in systems for r in s["res"]))

    # ---- CSV table ----
    csv_path = os.path.join(out_dir, "contacts_by_system.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["number", "system", "n_residues", "residues"])
        for s in systems:
            w.writerow([s["num"], s["name"], len(s["res"]),
                        ";".join(label[r] for r in s["res"])])
        w.writerow([])
        w.writerow(["POCKET_UNION", f"{len(systems)} systems", len(pocket),
                    ";".join(label[r] for r in pocket)])
    print(f"wrote {csv_path}")

    # ---- residue frequency / prevalence across systems ----
    from collections import Counter
    freq = Counter(r for s in systems for r in s["res"])
    nsys = len(systems)
    freq_path = os.path.join(out_dir, "residue_frequency.csv")
    with open(freq_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["residue", "n_systems", "pct_systems"])
        for r, c in sorted(freq.items(), key=lambda kv: (-kv[1], kv[0])):
            w.writerow([label[r], c, round(100 * c / nsys, 1)])
    print(f"wrote {freq_path}")

    # ---- pocket residue list ----
    txt_path = os.path.join(out_dir, "pocket_residues.txt")
    with open(txt_path, "w") as fh:
        fh.write(f"Reference pocket (residues within {cutoff} A of any inlier ligand, "
                 f"union over {len(systems)} systems)\n")
        fh.write(f"{len(pocket)} residues:\n")
        fh.write(";".join(label[r] for r in pocket) + "\n")
    print(f"wrote {txt_path}")

    # ---- HTML ----
    try:
        write_html(all_res, label, systems, pocket, cutoff, nmin, nmax,
                   os.path.join(out_dir, "pocket_contacts.html"))
        print(f"wrote {os.path.join(out_dir, 'pocket_contacts.html')}")
    except Exception as e:
        print(f"[warn] HTML skipped: {e}")

    print(f"\nPocket: {len(pocket)} ligand-touching residues:")
    print("  " + ";".join(label[r] for r in pocket))


def write_html(all_res, label, systems, pocket, cutoff, nmin, nmax, out_path):
    import plotly
    data = dict(
        residues=[{"n": r, "label": label[r]} for r in all_res],
        systems=[{"num": s["num"], "name": s["name"], "res": s["res"]} for s in systems],
        pocket=pocket, cutoff=cutoff, nmin=nmin, nmax=nmax)
    html = _HTML.replace("/*__PLOTLYJS__*/", plotly.offline.get_plotlyjs())
    html = html.replace("/*__DATA__*/", json.dumps(data))
    open(out_path, "w").write(html)


_HTML = r"""<!doctype html><html><head><meta charset="utf-8"><title>Ligand-touching residues</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{position:sticky;top:0;background:#f7f7f7;
 border-bottom:1px solid #ccc;padding:10px 14px;z-index:10;} #c input{padding:4px 6px;}
 #c label{margin-right:12px;} #hint{color:#666;font-size:12px;margin-top:6px;}
 button{padding:4px 10px;cursor:pointer;} .row{margin-bottom:6px;}
 #map{font-size:12px;margin:10px 14px;max-height:260px;overflow:auto;}
 #map table{border-collapse:collapse;} #map td,#map th{border:1px solid #ccc;padding:2px 8px;}
</style><script>/*__PLOTLYJS__*/</script></head><body>
<div id="c">
 <div class="row">
  <label>Systems (numbers): <input id="fsys" type="text" size="16" placeholder="all; e.g. 5,10-20"></label>
  <label>Residues (numbers): <input id="fres" type="text" size="16" placeholder="all; e.g. 20-40,84"></label>
 </div>
 <div class="row">
  Residues shown:
  <label><input type="radio" name="rv" value="all" checked> all 1-167</label>
  <label><input type="radio" name="rv" value="pocket"> pocket (ligand-touching, all systems)</label>
  <label><input type="radio" name="rv" value="selected"> selected systems only</label>
 </div>
 <div class="row"><button onclick="draw()">Show</button><button onclick="reset()">Reset</button>
  <button onclick="toggleMap()">Show/hide system-number table</button></div>
 <div id="hint">Each dot = residue is within CUTOFF of that system's ligand. x = residue
  (1-167), y = system number (alphabetical). Hover a dot for the system name + residue.
  "pocket" = residues touched by ANY system (the reference pocket); "selected systems only"
  = residues touched by just the systems you filtered to. Filter boxes accept lists/ranges
  (e.g. 5,10-20). The number->name map is in the table below.</div>
</div>
<div id="plot"></div>
<div id="map" style="display:none;"></div>
<script>
const DATA=/*__DATA__*/;
const LBL={}; DATA.residues.forEach(r=>LBL[r.n]=r.label);
const NAME={}; DATA.systems.forEach(s=>NAME[s.num]=s.name);
function ranges(s){const out=[];s.split(/[,\s]+/).forEach(t=>{t=t.trim();if(!t)return;
 const m=t.match(/^(\d+)-(\d+)$/);
 if(m){let a=+m[1],b=+m[2];for(let i=Math.min(a,b);i<=Math.max(a,b);i++)out.push(i);}
 else{const n=Number(t);if(!isNaN(n))out.push(n);}});return out;}
function radio(){return document.querySelector('input[name=rv]:checked').value;}
function draw(){
 const ssel=ranges(document.getElementById("fsys").value);
 const rsel=ranges(document.getElementById("fres").value);
 const sysShown=DATA.systems.filter(s=>!ssel.length||ssel.includes(s.num));
 const view=radio();
 let base;
 if(view==="all") base=DATA.residues.map(r=>r.n);
 else if(view==="pocket") base=DATA.pocket.slice();
 else base=[...new Set(sysShown.flatMap(s=>s.res))].sort((a,b)=>a-b);
 const rset=new Set(rsel.length?base.filter(r=>rsel.includes(r)):base);
 const R=[...rset].sort((a,b)=>a-b);
 const x=[],y=[],txt=[];
 sysShown.forEach(s=>s.res.forEach(r=>{if(rset.has(r)){x.push(r);y.push(s.num);
   txt.push(s.num+" "+s.name+" | "+LBL[r]);}}));
 const trace={x:x,y:y,text:txt,mode:"markers",type:"scatter",hoverinfo:"text",
   marker:{symbol:"square",size:6,color:"#1f77b4"}};
 const showRTicks=R.length<=45;
 const xaxis={title:"Residue",range:[(R.length?Math.min(...R):DATA.nmin)-1,
   (R.length?Math.max(...R):DATA.nmax)+1]};
 if(showRTicks){xaxis.tickvals=R;xaxis.ticktext=R.map(r=>LBL[r]);xaxis.tickangle=-90;}
 const yn=sysShown.map(s=>s.num);
 const yaxis={title:"System number",autorange:"reversed"};
 if(yn.length<=60){yaxis.tickvals=yn;yaxis.ticktext=yn.map(String);}
 Plotly.react("plot",[trace],{
   title:"Ligand-touching residues (within "+DATA.cutoff+" A) -- "+sysShown.length+" systems",
   xaxis:xaxis,yaxis:yaxis,hovermode:"closest",
   height:Math.max(320,Math.min(8000,12*sysShown.length+170)),
   margin:{l:80,r:20,t:50,b:showRTicks?110:50}},{responsive:true});
}
function reset(){document.getElementById("fsys").value="";document.getElementById("fres").value="";
 document.querySelector('input[name=rv][value=all]').checked=true;draw();}
function toggleMap(){const d=document.getElementById("map");
 if(d.style.display==="none"){let h="<table><tr><th>#</th><th>system</th><th>#residues</th></tr>";
   DATA.systems.forEach(s=>h+="<tr><td>"+s.num+"</td><td>"+s.name+"</td><td>"+s.res.length+"</td></tr>");
   d.innerHTML=h+"</table>";d.style.display="block";}else d.style.display="none";}
["fsys","fres"].forEach(id=>document.getElementById(id).addEventListener("keydown",e=>{if(e.key==="Enter")draw();}));
document.querySelectorAll('input[name=rv]').forEach(el=>el.addEventListener("change",draw));
draw();
</script></body></html>
"""


if __name__ == "__main__":
    main()
