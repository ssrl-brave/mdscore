#!/bin/bash
# ============================================================================
# run_gist.sh  -  ONE self-contained script for GIST water-thermodynamics.
#
# Usage:
#   bash run_gist.sh [SYSTEM_DIR] [options]
#     SYSTEM_DIR : folder with mdout.tleap/ (topology) ; used to auto-detect
#                  inputs and as the default output root. Default: current dir.
#   Options:
#     --traj PATH      trajectory to use (default: <SYSTEM_DIR>/mdout.md/md.nc)
#     --outdir PATH    output folder    (default: <SYSTEM_DIR>/analysis_output/gist)
#     --stride N       use every Nth frame (default 1 = all). e.g. --stride 10
#     --foreground     run synchronously and wait (default: background via nohup)
#     --doeij          also compute the slow water-water PAIR matrix (~1 hr).
#
# Auto-detects topology, ligand, grid center, temperature, water model, ions.
# Writes EVERYTHING into the output folder and runs GIST -> analysis -> ligand
# scoring. No paths are hardcoded.
#
# Outputs in the output folder:
#   gist-output.dat, gist-*.dx        raw GIST (per-voxel Esw/Eww/entropy/g_O)
#   gist-analysis-summary.txt         grid totals + ranked hydration sites
#   gist-hotspots.csv                 every site: coords, g_O, dG, Esw, Eww_ref, TdS
#   gist-displaceable.pdb             unfavorable dense waters (dG>0)
#   gist-conserved.pdb                favorable dense waters   (dG<0)
#   final_results_gist_water.txt      the 4 features (counts + summed dG)
#   reference.pdb, view_gist.pml      structure + PyMOL viewer for the sites
# ============================================================================
set -e

# ---- options ---------------------------------------------------------------
DOEIJ=""
STRIDE=1
TRAJ_OVERRIDE=""
OUTDIR_OVERRIDE=""
FOREGROUND=""
argv=()
while [ $# -gt 0 ]; do
  case "$1" in
    --doeij)      DOEIJ="doeij" ;;
    --stride)     STRIDE="$2"; shift ;;
    --traj)       TRAJ_OVERRIDE="$2"; shift ;;
    --outdir)     OUTDIR_OVERRIDE="$2"; shift ;;
    --foreground) FOREGROUND="1" ;;
    *)            argv+=("$1") ;;
  esac
  shift
done
set -- "${argv[@]}"

SYS="${1:-$PWD}"
SYS="$(cd "$SYS" && pwd)"
cd "$SYS"
echo "### System folder: $SYS"

# ---- locate topology & trajectory ------------------------------------------
PRMTOP=$(ls mdout.tleap/*.prmtop 2>/dev/null | head -1)
[ -z "$PRMTOP" ] && PRMTOP=$(ls *.prmtop 2>/dev/null | head -1)
if [ -n "$TRAJ_OVERRIDE" ]; then
    TRAJ="$TRAJ_OVERRIDE"
else
    TRAJ="mdout.md/md.nc"
    [ ! -e "$TRAJ" ] && TRAJ=$(ls mdout.md/*.nc 2>/dev/null | head -1)
fi
PDB=$(ls mdout.tleap/*.pdb 2>/dev/null | head -1)
MDOUT=$(ls mdout.md/md.out 2>/dev/null | head -1)
LEAP=$(ls mdout.tleap/leap.log 2>/dev/null | head -1)
[ -z "$LEAP" ] && LEAP=$(ls leap.log 2>/dev/null | head -1)
[ -z "$PRMTOP" ] && { echo "ERROR: no .prmtop found"; exit 1; }
[ -e "$TRAJ" ]  || { echo "ERROR: no trajectory found ($TRAJ)"; exit 1; }
echo "  topology  : $PRMTOP"
echo "  trajectory: $TRAJ"
echo "  stride    : $STRIDE"

# ---- ligand resname (non-protein, non-water, non-ion) ----------------------
STD="ALA ARG ASN ASP CYS CYX CYM GLN GLU GLY HIS HID HIE HIP ILE LEU LYS LYN \
MET PHE PRO SER THR TRP TYR VAL ASH GLH ACE NME NHE HYP \
WAT HOH H2O SOL TIP TP3 T4E TIP3 TIP4 OPC OP3 SPC EPW \
Na+ Cl- K+ NA CL K MG CA ZN Cs+ Rb+ Li+ IB IP IM"
LIG=$(awk '$1=="ATOM"||$1=="HETATM"{print $4}' "$PDB" | sort -u | while read r; do
        echo "$STD" | grep -qw "$r" || echo "$r"; done | head -1)
[ -z "$LIG" ] && { echo "ERROR: could not auto-detect ligand resname"; exit 1; }
echo "  ligand    : $LIG"

# ---- ions ------------------------------------------------------------------
IONMASK=""
IONS=$(awk '$1=="ATOM"||$1=="HETATM"{print $4}' "$PDB" | sort -u | \
       grep -iwE 'Na\+|Cl-|K\+|MG|CA|ZN|Cs\+|Rb\+|Li\+' | paste -sd, -)
[ -n "$IONS" ] && IONMASK="strip :$IONS"
echo "  ions      : ${IONS:-none}"

# ---- temperature -----------------------------------------------------------
TEMP=$(grep -oiE 'temp0[ ]*=[ ]*[0-9.]+' "$MDOUT" 2>/dev/null | head -1 | awk -F= '{gsub(/[^0-9.]/,"",$2); print $2}')
[ -z "$TEMP" ] && TEMP=298.15 && echo "  (temp not found, defaulting)"
echo "  temp      : $TEMP K"

# ---- water model -> refdens ------------------------------------------------
WBOX=$(grep -iE 'solvate(box|oct)' "$LEAP" 2>/dev/null | head -1 | grep -oiE '[A-Za-z0-9]+BOX' | grep -viE '^solvatebox$' | head -1 | tr '[:lower:]' '[:upper:]')
case "$WBOX" in
  OPCBOX)          REFDENS=0.03286 ; WMODEL=OPC ;;
  OPC3BOX)         REFDENS=0.03337 ; WMODEL=OPC3 ;;
  TIP4PEWBOX|T4E*) REFDENS=0.03329 ; WMODEL=TIP4P-Ew ;;
  TIP4PBOX)        REFDENS=0.03325 ; WMODEL=TIP4P ;;
  TIP3PBOX|SPCBOX) REFDENS=0.0334  ; WMODEL=TIP3P/SPC ;;
  *)               REFDENS=0.0334  ; WMODEL="unknown($WBOX)->3-point" ;;
esac
echo "  water     : $WMODEL  (refdens=$REFDENS)"

OUTDIR="${OUTDIR_OVERRIDE:-$SYS/analysis_output/gist}"
mkdir -p "$OUTDIR"

# ---- trajin line (with optional stride) ------------------------------------
if [ "$STRIDE" -gt 1 ] 2>/dev/null; then
    TRAJIN_LINE="trajin $TRAJ 1 last $STRIDE"
else
    TRAJIN_LINE="trajin $TRAJ"
fi

# ---- grid center via one-frame cpptraj pre-pass ----------------------------
cat > "$OUTDIR/.center.in" << EOF
parm $PRMTOP
trajin $TRAJ 1 1
autoimage
vector center :$LIG out $OUTDIR/.lig_center.dat
go
quit
EOF
cpptraj -i "$OUTDIR/.center.in" > "$OUTDIR/.center.log" 2>&1
read CX CY CZ <<< $(awk 'NR==2{printf "%.2f %.2f %.2f", $2,$3,$4}' "$OUTDIR/.lig_center.dat")
[ -z "$CX" ] && { echo "ERROR: grid-center pre-pass failed"; exit 1; }
echo "  gridcntr  : $CX $CY $CZ"

# ---- reference structure (frame 1, protein+ligand) -------------------------
cat > "$OUTDIR/make_reference.in" << EOF
parm $PRMTOP
trajin $TRAJ 1 1
autoimage
strip :WAT
trajout $OUTDIR/reference.pdb pdb
go
quit
EOF
cpptraj -i "$OUTDIR/make_reference.in" > "$OUTDIR/make_reference.log" 2>&1

# ---- gist.in (written into the output folder) ------------------------------
cat > "$OUTDIR/gist.in" << EOF
parm $PRMTOP
$TRAJIN_LINE

autoimage
rms first @CA
${IONMASK}

gist gridcntr $CX $CY $CZ \\
     griddim 40 40 40 \\
     gridspacn 0.50 \\
     refdens $REFDENS \\
     temp $TEMP \\
     doorder $DOEIJ \\
     prefix $OUTDIR/gist \\
     out $OUTDIR/gist-output.dat \\
     info info.dat
go
quit
EOF

# ---- PyMOL viewer ----------------------------------------------------------
cat > "$OUTDIR/view_gist.pml" << 'EOF'
# Run from this folder:  pymol view_gist.pml
load reference.pdb, complex
load gist-displaceable.pdb, displaceable
load gist-conserved.pdb, conserved
hide everything, complex
show cartoon, complex and polymer
color grey80, complex and polymer
show sticks, complex and not polymer
color yellow, complex and not polymer
util.cnc complex and not polymer
show spheres, displaceable or conserved
set sphere_scale, 0.4, displaceable or conserved
color red,  displaceable
color blue, conserved
label displaceable, "%.1f" % b
label conserved,    "%.1f" % b
set label_size, 14
bg_color white
zoom complex and not polymer, 8
EOF

# ---- analysis script (written into the output folder) ----------------------
cat > "$OUTDIR/analyze_gist.py" << 'PYEOF'
#!/usr/bin/env python
# Post-process gist-output.dat -> ranked hydration sites (displaceable/conserved).
# dG = Esw + (Eww - Eww_bulk) - (dTStrans + dTSorient), per site.
import sys, os, argparse
import numpy as np
ap = argparse.ArgumentParser()
ap.add_argument("gist_dir", nargs="?", default=".")
ap.add_argument("--gO", type=float, default=2.0)
ap.add_argument("--cluster", type=float, default=1.5)
ap.add_argument("--top", type=int, default=25)
a = ap.parse_args()
dat = os.path.join(a.gist_dir, "gist-output.dat")
if not os.path.isfile(dat): sys.exit("ERROR: %s not found" % dat)
with open(dat) as fh: hdr = fh.readline()
spacing = 0.5
for t in hdr.split():
    if t.startswith("spacing="): spacing = float(t.split("=")[1])
V = spacing**3
d = np.loadtxt(dat, skiprows=2)
X,Y,Z = d[:,1],d[:,2],d[:,3]; gO = d[:,5]
Esw_d,Eww_d = d[:,14],d[:,16]; Str_d,Sor_d = d[:,8],d[:,10]
Esw_n,Eww_n = d[:,15],d[:,17]; Str_n,Sor_n = d[:,9],d[:,11]
tot=lambda c: float(np.sum(c)*V)
bulk = (gO>0.8)&(gO<1.2)
Eww_bulk = float(np.median(Eww_n[bulk])) if bulk.sum()>50 else 0.0
dG_n = Esw_n + (Eww_n-Eww_bulk) - (Str_n+Sor_n)
cand = np.where(gO>=a.gO)[0]; order = cand[np.argsort(-gO[cand])]
sites=[]; taken=np.zeros(len(d),bool)
for i in order:
    if taken[i]: continue
    near=(np.abs(X-X[i])<=a.cluster)&(np.abs(Y-Y[i])<=a.cluster)&(np.abs(Z-Z[i])<=a.cluster)&(gO>=1.0)
    taken|=near; w=gO[near]
    sites.append(dict(x=float(np.average(X[near],weights=w)),y=float(np.average(Y[near],weights=w)),
        z=float(np.average(Z[near],weights=w)),gO=float(gO[i]),
        dG=float(np.average(dG_n[near],weights=w)),Esw=float(np.average(Esw_n[near],weights=w)),
        Eww_ref=float(np.average((Eww_n-Eww_bulk)[near],weights=w)),
        TdS=float(np.average((Str_n+Sor_n)[near],weights=w))))
sites.sort(key=lambda s:-s["dG"])
def wpdb(p,rows):
    with open(p,"w") as f:
        for n,s in enumerate(rows,1):
            b=max(-99.99,min(99.99,s["dG"]))
            f.write("HETATM%5d  O   HOH A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n"%(n,n,s["x"],s["y"],s["z"],min(99.99,s["gO"]),b))
        f.write("END\n")
disp=[s for s in sites if s["dG"]>0][:a.top]
cons=sorted([s for s in sites if s["dG"]<0],key=lambda s:s["dG"])[:a.top]
wpdb(os.path.join(a.gist_dir,"gist-displaceable.pdb"),disp)
wpdb(os.path.join(a.gist_dir,"gist-conserved.pdb"),cons)
with open(os.path.join(a.gist_dir,"gist-hotspots.csv"),"w") as f:
    f.write("rank,x,y,z,g_O,dG,Esw,Eww_ref,TdS\n")
    for n,s in enumerate(sites,1):
        f.write("%d,%.3f,%.3f,%.3f,%.2f,%.3f,%.3f,%.3f,%.3f\n"%(n,s["x"],s["y"],s["z"],s["gO"],s["dG"],s["Esw"],s["Eww_ref"],s["TdS"]))
L=[]
L.append("GIST ANALYSIS SUMMARY (spacing=%.3f A, voxel=%.4f A^3)"%(spacing,V)); L.append("="*60)
L.append("Grid totals: Esw=%.2f  Eww=%.2f  dTStrans=%.2f  dTSorient=%.2f"%(tot(Esw_d),tot(Eww_d),tot(Str_d),tot(Sor_d)))
L.append("bulk Eww/water (ref) = %.3f kcal/mol"%Eww_bulk)
L.append("Sites (g_O>=%.1f): %d   displaceable(dG>0): %d   conserved(dG<0): %d"%(a.gO,len(sites),sum(s["dG"]>0 for s in sites),sum(s["dG"]<0 for s in sites)))
L.append(""); L.append("TOP DISPLACEABLE (dG>0):"); L.append("  %-3s %8s %8s %8s %6s %8s"%("#","x","y","z","g_O","dG"))
for n,s in enumerate(disp,1): L.append("  %-3d %8.2f %8.2f %8.2f %6.1f %8.2f"%(n,s["x"],s["y"],s["z"],s["gO"],s["dG"]))
L.append(""); L.append("TOP CONSERVED (dG<0):"); L.append("  %-3s %8s %8s %8s %6s %8s"%("#","x","y","z","g_O","dG"))
for n,s in enumerate(cons,1): L.append("  %-3d %8.2f %8.2f %8.2f %6.1f %8.2f"%(n,s["x"],s["y"],s["z"],s["gO"],s["dG"]))
out="\n".join(L)
open(os.path.join(a.gist_dir,"gist-analysis-summary.txt"),"w").write(out+"\n")
print(out)
PYEOF

# ---- ligand-scoring script (written into the output folder) ----------------
cat > "$OUTDIR/score_ligand.py" << 'PYEOF'
#!/usr/bin/env python
# The 4 features: displaceable waters the ligand overlaps (+sum dG);
#                 conserved waters near the ligand (+sum dG).
# NOTE: on a holo run (ligand present in MD) the OVERLAP counts are ~0 by
# construction; overlap is meaningful only for apo / fragment-growing runs.
import sys, os, csv, argparse
import numpy as np
ap = argparse.ArgumentParser()
ap.add_argument("gist_dir", nargs="?", default=".")
ap.add_argument("--overlap", type=float, default=1.4)
ap.add_argument("--near", type=float, default=5.0)
ap.add_argument("--lig", default=None)
a = ap.parse_args()
ref=os.path.join(a.gist_dir,"reference.pdb"); csvf=os.path.join(a.gist_dir,"gist-hotspots.csv")
for f in (ref,csvf):
    if not os.path.isfile(f): sys.exit("ERROR: %s not found"%f)
STD=set("ALA ARG ASN ASP CYS CYX CYM GLN GLU GLY HIS HID HIE HIP ILE LEU LYS LYN MET PHE PRO SER THR TRP TYR VAL ASH GLH ACE NME NHE HYP WAT HOH H2O SOL NA CL K MG CA ZN".split())
lig=[]; seen=set()
for ln in open(ref):
    if ln[:6] in ("ATOM  ","HETATM"):
        rn=ln[17:20].strip(); seen.add(rn)
        if (rn==a.lig) if a.lig else (rn not in STD):
            lig.append((float(ln[30:38]),float(ln[38:46]),float(ln[46:54])))
if not lig: sys.exit("ERROR: no ligand atoms (residues: %s). Use --lig."%",".join(sorted(seen)))
lig=np.array(lig)
S=[]
for row in csv.DictReader(open(csvf)):
    S.append((float(row["x"]),float(row["y"]),float(row["z"]),float(row["dG"])))
S=np.array(S); xyz,dG=S[:,:3],S[:,3]
dmin=np.sqrt(((xyz[:,None,:]-lig[None,:,:])**2).sum(-1)).min(1)
disp=dG>0; cons=dG<0; near=dmin<=a.near
n1=int(disp.sum()); s1=float(dG[disp].sum())          # ALL displaceable sites in the map
n2=int((cons&near).sum()); s2=float(dG[cons&near].sum())
txt=("GIST hydration-site features (near<=%.1f A of any ligand atom)\n"%(a.near)+
     "1. displaceable-water sites (total)              : %d\n"%n1+
     "2. total dG of displaceable sites                : %+.2f kcal/mol\n"%s1+
     "3. conserved-water sites within %.1f A of ligand : %d\n"%(a.near,n2)+
     "4. total dG of those conserved sites             : %+.2f kcal/mol\n"%s2)
print(txt)
open(os.path.join(a.gist_dir,"final_results_gist_water.txt"),"w").write(txt)
PYEOF

# ---- launch: GIST -> analysis -> ligand scoring ----------------------------
if [ -n "$DOEIJ" ]; then EST="~1 hr (doeij ON)"; else EST="minutes (doeij off)"; fi
RUN="
  cpptraj -i '$OUTDIR/gist.in' > '$OUTDIR/gist.log' 2>&1 && \
  python '$OUTDIR/analyze_gist.py' '$OUTDIR' > '$OUTDIR/analysis.log' 2>&1 && \
  { python '$OUTDIR/score_ligand.py' '$OUTDIR' > '$OUTDIR/score.log' 2>&1 || true; }
"
if [ -n "$FOREGROUND" ]; then
    echo "### Running GIST + analysis in foreground ($EST)..."
    bash -c "$RUN"
    echo "### Results in: $OUTDIR  (final_results_gist_water.txt)"
else
    echo "### Launching GIST + analysis in background ($EST)..."
    nohup bash -c "$RUN" &
    echo "### PID $! -- monitor with:  tail -f $OUTDIR/gist.log"
    echo "### Results in: $OUTDIR  (gist-analysis-summary.txt, gist-hotspots.csv, final_results_gist_water.txt)"
fi
