#!/usr/bin/env python
"""
step1_fpocket.py  --  run fpocket on the apo protein.pdb and list its pockets,
with a per-residue "depth" (deep-inside vs rim) for every pocket residue.

Depth is reported two ways:
  - alpha_radius_A : mean radius of the fpocket alpha spheres the residue borders.
                     SMALL = deep (tight, buried cleft); LARGE = rim (open mouth).
  - sasa_A2        : residue solvent-accessible surface area (mdtraj).
                     LOW = buried = deep; HIGH = exposed = rim.

Output (in --out-dir, default <inliers>/fpocket):
  protein_out/                fpocket's raw output
  pockets.csv                 pocket_id, volume_A3, n_residues, residues
  pocket_residues_depth.csv   pocket_id, residue, alpha_radius_A, n_alpha, sasa_A2
                              (sorted deep -> rim within each pocket)
  pockets.txt                 human-readable

USAGE
  conda activate mdpipe
  python step1_fpocket.py --inliers-dir /data/mansur/mac1_boltz_inliers
"""
import argparse, csv, glob, json, os, re, shutil, subprocess, sys
import numpy as np

# Tien et al. (2013) theoretical max ASA (A^2) per residue, for relative SASA (RSA)
MAXASA = {"ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
          "GLU": 223.0, "GLN": 225.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
          "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
          "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0}
_VAR = {"HIE": "HIS", "HID": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS",
        "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "ARN": "ARG", "TYM": "TYR"}


def rel_sasa(resname, sasa_A2):
    """Relative SASA = SASA / max ASA for that residue type (0=buried, ~1=exposed)."""
    mx = MAXASA.get(_VAR.get(resname, resname))
    if not mx or sasa_A2 != sasa_A2:      # nan check
        return float("nan")
    return round(sasa_A2 / mx, 3)


def read_alpha(path):
    xs, rr = [], []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            p = line.split()
            try:
                xs.append([float(p[5]), float(p[6]), float(p[7])]); rr.append(float(p[9]))
            except (IndexError, ValueError):
                continue
    return np.array(xs, float), np.array(rr, float)


def read_atm(path):
    """lining atoms: return list of (resSeq, resname, x, y, z)."""
    out = []
    for line in open(path):
        if line.startswith("ATOM"):
            try:
                out.append((int(line[22:26]), line[17:20].strip(),
                            float(line[30:38]), float(line[38:46]), float(line[46:54])))
            except ValueError:
                continue
    return out


def read_prot(path):
    """all protein atoms: coords Nx3, resSeq N, resname list."""
    xs, rs, rn = [], [], []
    for line in open(path):
        if line.startswith("ATOM"):
            try:
                xs.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                rs.append(int(line[22:26])); rn.append(line[17:20].strip())
            except ValueError:
                continue
    return np.array(xs, float), np.array(rs, int), rn


def read_lig(path):
    xs = []
    for line in open(path):
        if line.startswith(("HETATM", "ATOM")):
            try:
                xs.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                continue
    return np.array(xs, float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inliers-dir", required=True)
    ap.add_argument("--protein", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--fpocket", default="fpocket")
    ap.add_argument("--ligands", default=None, help="default <inliers>/ligands")
    ap.add_argument("--residue-cutoff", type=float, default=5.0,
                    help="radius (A) around a pocket center for near-center residues")
    ap.add_argument("--ligand-cutoff", type=float, default=2.0,
                    help="radius (A) around a pocket center for ligand-atom overlay")
    ap.add_argument("--border-tol", type=float, default=1.5,
                    help="a residue atom borders an alpha sphere if within this "
                         "distance of the sphere surface (A)")
    args = ap.parse_args()

    prot = args.protein or os.path.join(args.inliers_dir, "protein.pdb")
    out_dir = args.out_dir or os.path.join(args.inliers_dir, "fpocket")
    os.makedirs(out_dir, exist_ok=True)
    if not os.path.isfile(prot):
        sys.exit(f"ERROR: {prot} not found")

    # run fpocket on protein.pdb inside out_dir (so protein_out lands there)
    fp_out = os.path.join(out_dir, "protein_out")
    if not os.path.isdir(fp_out):
        shutil.copy(prot, os.path.join(out_dir, "protein.pdb"))
        subprocess.run([args.fpocket, "-f", "protein.pdb"],
                       cwd=out_dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    # real volume per pocket (the "Volume :" line, NOT "Volume score:")
    vol = {}
    info = glob.glob(os.path.join(fp_out, "*_info.txt"))
    if info:
        cur = None
        for line in open(info[0]):
            s = line.strip()
            m = re.match(r"Pocket\s+(\d+)", s)
            if m:
                cur = int(m.group(1))
            elif cur is not None and s.startswith("Volume") and "score" not in s and ":" in s:
                try:
                    vol[cur] = float(s.split(":")[1])
                except (IndexError, ValueError):
                    pass

    # per-residue SASA of the whole apo protein (mdtraj), A^2
    sasa_by_res = {}
    try:
        import mdtraj as md
        t = md.load(prot)
        sasa = md.shrake_rupley(t, mode="residue")[0] * 100.0   # nm^2 -> A^2
        for r, val in zip(t.topology.residues, sasa):
            sasa_by_res[r.resSeq] = float(val)
    except Exception as e:
        print(f"[warn] SASA skipped: {e}")

    pdir = os.path.join(fp_out, "pockets")
    pockets = []
    depth_rows = []
    centers = {}                       # pocket_id -> (x, y, z) centroid of alpha spheres
    for atmf in sorted(glob.glob(os.path.join(pdir, "pocket*_atm.pdb")),
                       key=lambda p: int(re.search(r"pocket(\d+)_atm", p).group(1))):
        pid = int(re.search(r"pocket(\d+)_atm", atmf).group(1))
        ac, ar = read_alpha(os.path.join(pdir, f"pocket{pid}_vert.pqr"))
        if len(ac):
            centers[pid] = ac.mean(axis=0)
        atoms = read_atm(atmf)
        # group atoms by residue
        byres = {}
        for seq, nm, x, y, z in atoms:
            byres.setdefault(seq, [nm, []])[1].append([x, y, z])
        res_depth = {}
        for seq, (nm, coords) in byres.items():
            C = np.array(coords)
            bordered = []
            if len(ac):
                for a in C:
                    dd = np.linalg.norm(ac - a, axis=1) - ar         # gap to sphere surface
                    near = ar[dd <= args.border_tol]
                    if len(near):
                        bordered.extend(near.tolist())
                    else:                                            # fallback: nearest sphere
                        bordered.append(float(ar[np.argmin(np.abs(dd))]))
            mean_ar = round(float(np.mean(bordered)), 2) if bordered else 0.0
            sa = round(sasa_by_res.get(seq, float("nan")), 1)
            res_depth[seq] = (nm, mean_ar, len(bordered), sa, rel_sasa(nm, sa))
        residues = [f"{res_depth[s][0]}{s}" for s in sorted(res_depth)]
        pockets.append((pid, round(vol.get(pid, 0.0), 1), residues))
        # depth rows sorted deep -> rim (smallest alpha radius first)
        for seq in sorted(res_depth, key=lambda s: res_depth[s][1]):
            nm, mar, nb, sa, rsa = res_depth[seq]
            depth_rows.append([pid, f"{nm}{seq}", mar, nb, sa, rsa])

    pockets.sort(key=lambda p: p[1], reverse=True)

    with open(os.path.join(out_dir, "pockets.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pocket_id", "volume_A3", "n_residues", "residues"])
        for pid, v, res in pockets:
            w.writerow([pid, v, len(res), ";".join(res)])

    rc = args.residue_cutoff
    lc = args.ligand_cutoff
    # (1) protein residues within rc of each pocket center
    Pxyz, Pres, Prn = read_prot(prot)
    reslabel = {}
    for s, nm in zip(Pres, Prn):
        reslabel.setdefault(int(s), f"{nm}{int(s)}")
    near_res = {}
    for pid, c in centers.items():
        d = np.linalg.norm(Pxyz - c, axis=1)
        hit = sorted(set(int(r) for r in Pres[d <= rc]))
        near_res[pid] = [reslabel[r] for r in hit]

    with open(os.path.join(out_dir, "pocket_centers.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pocket_id", "volume_A3", "center_x", "center_y", "center_z",
                    f"n_residues_within_{rc}A", f"residues_within_{rc}A"])
        for pid, v, _ in pockets:
            c = centers.get(pid)
            if c is not None:
                nr = near_res.get(pid, [])
                w.writerow([pid, v, round(float(c[0]), 3), round(float(c[1]), 3),
                            round(float(c[2]), 3), len(nr), ";".join(nr)])

    # (2) overlay ligands: which have >=1 atom within cc of each pocket center
    ligdir = args.ligands or os.path.join(args.inliers_dir, "ligands")
    lig_files = sorted(glob.glob(os.path.join(ligdir, "*.pdb")),
                       key=lambda p: os.path.basename(p).lower())
    ligs = []
    for lf in lig_files:
        L = read_lig(lf)
        if len(L):
            ligs.append((re.sub(r"(_ligand)?\.pdb$", "", os.path.basename(lf)), L))
    nlig = len(ligs)
    with open(os.path.join(out_dir, "pocket_center_ligands.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pocket_id", "center_cutoff_A", "n_ligands_within", "pct_ligands",
                    "ligands"])
        for pid, v, _ in pockets:
            c = centers.get(pid)
            if c is None:
                continue
            hits = [nm for nm, L in ligs
                    if np.linalg.norm(L - c, axis=1).min() <= lc]
            w.writerow([pid, lc, len(hits),
                        round(100*len(hits)/nlig, 1) if nlig else 0.0,
                        ";".join(hits)])
    print(f"\nresidue-cutoff {rc} A ; ligand-cutoff {lc} A ; {nlig} ligands")
    for pid, v, _ in pockets:
        c = centers.get(pid)
        if c is None:
            continue
        n = sum(1 for nm, L in ligs if np.linalg.norm(L - c, axis=1).min() <= lc)
        print(f"  pocket {pid:>2}: {len(near_res.get(pid,[])):3d} residues within {rc}A"
              f" | {n:4d} ligands within {lc}A ({100*n/nlig:.1f}%)" if nlig else "")

    with open(os.path.join(out_dir, "pocket_residues_depth.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pocket_id", "residue", "alpha_radius_A", "n_alpha_bordered",
                    "sasa_A2", "rel_sasa"])
        # order by pocket volume rank, then deep->rim within pocket
        order = {pid: r for r, (pid, _, _) in enumerate(pockets)}
        for row in sorted(depth_rows, key=lambda x: (order.get(x[0], 999), x[2])):
            w.writerow(row)

    lines = [f"fpocket on {prot}", f"{len(pockets)} pockets (sorted by volume).",
             "depth per residue: alpha_radius small=deep/large=rim ; "
             "rel_sasa (RSA) low=buried (< ~0.20 = buried) ; sasa = absolute A^2", ""]
    drow_by_pid = {}
    for row in depth_rows:
        drow_by_pid.setdefault(row[0], []).append(row)
    for pid, v, res in pockets:
        lines.append(f"pocket {pid}: volume {v} A^3, {len(res)} residues (deep -> rim):")
        for _, r, mar, nb, sa, rsa in sorted(drow_by_pid.get(pid, []), key=lambda x: x[2]):
            lines.append(f"    {r:<8s} alpha_radius {mar:>5} A   RSA {rsa:>6}   sasa {sa:>6} A^2")
    open(os.path.join(out_dir, "pockets.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

    # HTML: filterable table of (pocket, residue, alpha_radius, sasa)
    entries = []
    volmap = {pid: v for pid, v, _ in pockets}
    for pid, res, mar, nb, sa, rsa in depth_rows:
        m = re.match(r"([A-Za-z]+)(\d+)", res)
        entries.append(dict(p=pid, vol=volmap.get(pid, 0.0), res=res,
                            nm=(m.group(1).upper() if m else res),
                            n=(int(m.group(2)) if m else 0),
                            a=mar, na=nb, s=(None if sa != sa else sa),
                            r=(None if rsa != rsa else rsa)))
    try:
        write_html(entries, os.path.join(out_dir, "pockets.html"))
        print(f"\nwrote {out_dir}/pockets.csv, pocket_residues_depth.csv, pockets.txt, pockets.html, protein_out/")
    except Exception as e:
        print(f"[warn] HTML skipped: {e}")


def write_html(entries, out_path):
    open(out_path, "w").write(_HTML.replace("/*__DATA__*/", json.dumps(entries)))


_HTML = r"""<!doctype html><html><head><meta charset="utf-8"><title>fpocket pockets & residue depth</title>
<style>
 body{font-family:sans-serif;margin:0;} #c{position:sticky;top:0;background:#f7f7f7;
 border-bottom:1px solid #ccc;padding:10px 14px;} #c input{padding:4px 6px;} #c label{margin-right:12px;}
 button{padding:4px 10px;cursor:pointer;} #hint{color:#666;font-size:12px;margin-top:6px;}
 table{border-collapse:collapse;font-size:13px;margin:10px 14px;} td,th{border:1px solid #bbb;padding:3px 8px;text-align:left;}
 th{background:#eee;cursor:pointer;} #count{margin:8px 14px;font-size:13px;color:#333;}
</style></head><body>
<div id="c">
 <b>fpocket pockets &amp; per-residue depth</b> — alpha_radius small = deep, large = rim; SASA low = buried = deep.<br>
 <label>Pocket #: <input id="fp" size="10" placeholder="all; e.g. 1 or 1,6"></label>
 <label>Residue: <input id="fr" size="12" placeholder="all; e.g. ASP20 / 20 / ASP"></label>
 <label>alpha_radius: <input id="a1" size="4" placeholder="min"> <input id="a2" size="4" placeholder="max"> A</label>
 <label>rel_SASA: <input id="r1" size="4" placeholder="min"> <input id="r2" size="4" placeholder="max"></label>
 <label>SASA: <input id="s1" size="5" placeholder="min"> <input id="s2" size="5" placeholder="max"> A^2</label>
 <button onclick="draw()">Show</button><button onclick="reset()">Reset</button>
 <div id="hint">(1) type a pocket → all its residues. (2) type a residue → every pocket it
  is in. (3) filter by alpha_radius / rel_SASA / SASA min-max (empty = no limit).
  rel_SASA (RSA): low = buried, &lt; ~0.20 = buried, &gt; ~0.25 = exposed. Click a header to sort.</div>
</div>
<div id="count"></div>
<table id="tbl"><thead></thead><tbody></tbody></table>
<script>
const DATA=/*__DATA__*/;
let sortKey="p", sortAsc=true;
function nums(s){return s.split(/[,\s]+/).map(t=>t.trim()).filter(x=>x.length);}
function num(id){const v=parseFloat(document.getElementById(id).value);return isNaN(v)?null:v;}
function resMatch(e,tok){const T=tok.toUpperCase();
 if(e.res.toUpperCase()===T) return true;
 if(/^\d+$/.test(T)) return String(e.n)===T;
 if(/^[A-Z]+$/.test(T)) return e.nm===T;
 return false;}
function draw(){
 const fp=nums(document.getElementById("fp").value).map(Number);
 const fr=nums(document.getElementById("fr").value);
 const a1=num("a1"),a2=num("a2"),r1=num("r1"),r2=num("r2"),s1=num("s1"),s2=num("s2");
 let rows=DATA.filter(e=>
   (!fp.length||fp.includes(e.p)) &&
   (!fr.length||fr.some(t=>resMatch(e,t))) &&
   (a1===null||e.a>=a1)&&(a2===null||e.a<=a2) &&
   (r1===null||(e.r!==null&&e.r>=r1))&&(r2===null||(e.r!==null&&e.r<=r2)) &&
   (s1===null||(e.s!==null&&e.s>=s1))&&(s2===null||(e.s!==null&&e.s<=s2)));
 rows.sort((x,y)=>{let d=(x[sortKey]>y[sortKey])?1:(x[sortKey]<y[sortKey])?-1:0;return sortAsc?d:-d;});
 const cols=[["p","pocket"],["vol","volume A^3"],["res","residue"],["a","alpha_radius A"],["r","rel_SASA"],["s","SASA A^2"],["na","n_alpha"]];
 document.querySelector("#tbl thead").innerHTML="<tr>"+cols.map(c=>"<th onclick=\"sortBy('"+c[0]+"')\">"+c[1]+"</th>").join("")+"</tr>";
 document.querySelector("#tbl tbody").innerHTML=rows.map(e=>"<tr>"+
   cols.map(c=>"<td>"+(e[c[0]]===null?"-":e[c[0]])+"</td>").join("")+"</tr>").join("");
 document.getElementById("count").textContent=rows.length+" residue rows";
}
function sortBy(k){if(sortKey===k)sortAsc=!sortAsc;else{sortKey=k;sortAsc=true;}draw();}
function reset(){["fp","fr","a1","a2","r1","r2","s1","s2"].forEach(id=>document.getElementById(id).value="");draw();}
["fp","fr","a1","a2","r1","r2","s1","s2"].forEach(id=>document.getElementById(id).addEventListener("keydown",e=>{if(e.key==="Enter")draw();}));
draw();
</script></body></html>
"""


if __name__ == "__main__":
    main()
