#!/usr/bin/env python
###############################################################################
# dihedral_entropy.py
#
# Dihedral-histogram configurational entropy of a ligand from an MD
# trajectory, as a single binding feature.
#
#   Per rotatable bond:   S = -R * sum_i p_i ln p_i      (plug-in estimator)
#   Miller-Madow bias correction (added in nats, then scaled by R):
#                         H_MM = H_plugin + (m_hat - 1) / (2 N)
#   with R = 1.987 cal/mol/K, m_hat = number of occupied bins, N = frames.
#
# Total ligand dihedral entropy = sum over all rotatable bonds.
#
# The script is system-agnostic: every path/name/parameter is a CLI option.
# Temperature does NOT change S (S is purely from the histogram probabilities);
# it is used ONLY to report T*S (kcal/mol), the bound-state entropy energy term.
#
# OUTPUTS (in --outdir):
#   rotatable_bonds.txt            audit: which torsions measured / dropped & why
#   dihedral_angles.dat            raw cpptraj dihedral angles per frame
#   dihedral_entropy_per_bond.csv  per bond: N, occupied bins, S_plugin, S_MM
#   dihedral_entropy_per_bin.csv   FULL derivation: per bond, each bin's frame
#                                  fraction p_i and -p_i ln p_i (Shannon terms)
#   dihedral_entropy_summary.csv   totals: n_bonds, S_total, T*S, temperature
#
# Requires (inside your activated 'amber' conda env): cpptraj (PATH), rdkit, numpy.
#
# Usage (paths default relative to --system):
#   python dihedral_entropy.py --system /path/to/system_mapped
# Or point at explicit inputs (what do_analysis does, per trial):
#   python dihedral_entropy.py --prmtop protein.top --traj protein.nc \
#          --mol2 ligand.mol2 --outdir OUT/trial_1/dihedral_entropy
###############################################################################

import argparse
import os
import re
import subprocess
import sys

import numpy as np

R_CAL = 1.987            # gas constant, cal/mol/K  (entropy units)

# Standard RDKit rotatable-bond definition: single, non-ring bond between two
# non-terminal atoms, excluding triple bonds. Kept explicit & auditable.
ROT_SMARTS = "[!$(*#*)&!D1]-!@[!$(*#*)&!D1]"


# --------------------------------------------------------------------------- #
#  CLI
# --------------------------------------------------------------------------- #
def parse_args():
    p = argparse.ArgumentParser(
        description="Dihedral-histogram configurational entropy of a ligand.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--system", default=".",
                   help="Base system directory; other paths default relative to it.")
    p.add_argument("--prmtop", default=None,
                   help="Topology. Default: <system>/analysis_output/protein.top")
    p.add_argument("--traj", default=None,
                   help="Trajectory. Default: <system>/analysis_output/protein.nc")
    p.add_argument("--mol2", default=None,
                   help="Ligand mol2 with bond orders (antechamber). "
                        "Default: <system>/mdout.antechamber/ligand.mol2")
    p.add_argument("--outdir", default=None,
                   help="Output directory. Default: <system>/analysis_output/dihedral_entropy")
    p.add_argument("--resid", type=int, default=None,
                   help="Ligand residue number in the topology. Default: auto-detect.")
    p.add_argument("--resname", default=None,
                   help="Ligand residue name. Default: read from the mol2.")
    p.add_argument("--binwidth", type=float, default=10.0,
                   help="Histogram bin width in degrees (range fixed to -180..180).")
    p.add_argument("--temp", type=float, default=298.15,
                   help="Temperature (K) for the T*S report.")
    p.add_argument("--nframes", type=int, default=0,
                   help="Frames to read (0 = all).")
    p.add_argument("--cpptraj", default="cpptraj", help="Path to cpptraj executable.")
    p.add_argument("--include-h-torsions", action="store_true",
                   help="Also include rotatable bonds whose torsion needs a hydrogen "
                        "end atom (e.g. -NH2/-OH/-CH3). Default: heavy-atom torsions only.")
    return p.parse_args()


# --------------------------------------------------------------------------- #
#  mol2 parsing -> RDKit molecule
# --------------------------------------------------------------------------- #
def parse_mol2(path):
    atoms, bonds, resname, section = [], [], None, None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("@<TRIPOS>"):
                section = s.split(">", 1)[1]
                continue
            if not s:
                continue
            if section == "ATOM":
                f = s.split()
                atoms.append((int(f[0]), f[1]))
                if len(f) >= 8 and resname is None:
                    resname = f[7]
            elif section == "BOND":
                f = s.split()
                bonds.append((int(f[1]), int(f[2]), f[3]))
    return atoms, bonds, resname


_TWO_LETTER = {"CL": "Cl", "BR": "Br", "NA": "Na", "MG": "Mg", "ZN": "Zn", "FE": "Fe"}


def element_from_name(name):
    tok = re.match(r"[A-Za-z]{1,2}", name).group(0)
    if len(tok) >= 2 and tok[:2].upper() in _TWO_LETTER:
        return _TWO_LETTER[tok[:2].upper()]
    return tok[0].upper()


def build_mol(mol2_path):
    from rdkit import Chem

    atoms, bonds, _ = parse_mol2(mol2_path)
    rw = Chem.RWMol()
    idxmap, names = {}, []
    for mol2_idx, name in atoms:
        a = Chem.Atom(element_from_name(name))
        a.SetProp("_Name", name)
        idxmap[mol2_idx] = rw.AddAtom(a)
        names.append(name)

    bt = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE,
          "3": Chem.BondType.TRIPLE, "ar": Chem.BondType.AROMATIC,
          "am": Chem.BondType.SINGLE}
    for i, j, order in bonds:
        rw.AddBond(idxmap[i], idxmap[j], bt.get(order, Chem.BondType.SINGLE))

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        print(f"  [warn] RDKit sanitize incomplete ({exc}); using graph as-is.")
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)
    return mol, names


# --------------------------------------------------------------------------- #
#  Auto-detect the ligand residue number from an Amber topology.
# --------------------------------------------------------------------------- #
def _read_amber_block(path, flag):
    out, grabbing, skip_fmt = [], False, False
    with open(path) as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                grabbing = (line.split()[1] == flag)
                skip_fmt = grabbing
                continue
            if grabbing:
                if skip_fmt and line.startswith("%FORMAT"):
                    skip_fmt = False
                    continue
                if line.startswith("%"):
                    break
                out.append(line.rstrip("\n"))
    return out


def parse_amber_residues(prmtop):
    labels = []
    for line in _read_amber_block(prmtop, "RESIDUE_LABEL"):
        for i in range(0, len(line), 4):
            name = line[i:i + 4].strip()
            if name:
                labels.append(name)
    ptrs = [int(x) for line in _read_amber_block(prmtop, "RESIDUE_POINTER")
            for x in line.split()]
    natom_tokens = [int(x) for line in _read_amber_block(prmtop, "POINTERS")
                    for x in line.split()]
    natom = natom_tokens[0]
    counts = [(ptrs[i + 1] - ptrs[i]) if i + 1 < len(ptrs) else (natom - ptrs[i] + 1)
              for i in range(len(ptrs))]
    return list(zip(labels, counts))


def detect_resid(prmtop, lig_resname, lig_natoms):
    residues = parse_amber_residues(prmtop)
    by_name = [i + 1 for i, (nm, _) in enumerate(residues) if nm == lig_resname]
    if len(by_name) == 1:
        return by_name[0]
    if len(by_name) > 1:
        exact = [r for r in by_name if residues[r - 1][1] == lig_natoms]
        if len(exact) == 1:
            return exact[0]
        raise SystemExit(f"ERROR: residue name '{lig_resname}' occurs {len(by_name)} times "
                         f"in {prmtop} and atom count did not disambiguate. "
                         f"Pass --resid explicitly.")
    by_count = [i + 1 for i, (_, n) in enumerate(residues) if n == lig_natoms]
    if len(by_count) == 1:
        print(f"  [info] resname '{lig_resname}' not in topology; matched ligand by "
              f"atom count ({lig_natoms}) -> residue {by_count[0]} "
              f"('{residues[by_count[0]-1][0]}').")
        return by_count[0]
    raise SystemExit(f"ERROR: could not auto-detect ligand residue in {prmtop} "
                     f"(resname '{lig_resname}' not found; {len(by_count)} residues have "
                     f"{lig_natoms} atoms). Pass --resid explicitly.")


# --------------------------------------------------------------------------- #
#  Rotatable-bond -> dihedral quartet selection
# --------------------------------------------------------------------------- #
def is_heavy(atom):
    return atom.GetAtomicNum() > 1


def choose_end_atom(mol, center_idx, exclude_idx, heavy_only):
    center = mol.GetAtomWithIdx(center_idx)
    nbrs = [n for n in center.GetNeighbors() if n.GetIdx() != exclude_idx]
    heavy = sorted((n.GetIdx() for n in nbrs if is_heavy(n)))
    if heavy:
        return heavy[0]
    if heavy_only:
        return None
    light = sorted(n.GetIdx() for n in nbrs)
    return light[0] if light else None


def find_torsions(mol, names, heavy_only):
    from rdkit import Chem

    patt = Chem.MolFromSmarts(ROT_SMARTS)
    kept, dropped = [], []
    seen = set()
    for b, c in mol.GetSubstructMatches(patt):
        key = tuple(sorted((b, c)))
        if key in seen:
            continue
        seen.add(key)
        a = choose_end_atom(mol, b, c, heavy_only)
        d = choose_end_atom(mol, c, b, heavy_only)
        if a is None or d is None:
            dropped.append((names[b], names[c],
                            "no heavy end atom (terminal group; enable --include-h-torsions to keep)"))
            continue
        kept.append({"a": a, "b": b, "c": c, "d": d,
                     "names": (names[a], names[b], names[c], names[d])})
    return kept, dropped


# --------------------------------------------------------------------------- #
#  cpptraj: measure dihedrals over the trajectory
# --------------------------------------------------------------------------- #
def run_cpptraj(cpptraj, prmtop, traj, resid, torsions, nframes, angles_dat, cpptraj_in):
    trajin = f"trajin {traj}" + (f" 1 {nframes}" if nframes and nframes > 0 else "")
    lines = [f"parm {prmtop}", trajin]
    for k, t in enumerate(torsions, 1):
        na, nb, nc, nd = t["names"]
        lines.append(
            f"dihedral d{k} :{resid}@{na} :{resid}@{nb} :{resid}@{nc} :{resid}@{nd} out {angles_dat}"
        )
    lines += ["go", "quit"]
    with open(cpptraj_in, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    res = subprocess.run([cpptraj, "-i", cpptraj_in], capture_output=True, text=True)
    log = res.stdout + res.stderr
    if res.returncode != 0:
        print(log)
        sys.exit(f"ERROR: cpptraj failed (exit {res.returncode}). See input {cpptraj_in}.")
    if re.search(r"selected\s+0\s+atoms", log) or "Warning: One or more masks" in log:
        print(log)
        sys.exit("ERROR: an atom mask selected 0 atoms — check that ligand atom names "
                 "in the mol2 match the topology (heavy atoms should always match).")
    return log


# --------------------------------------------------------------------------- #
#  Histogram + entropy (now also returns the per-bin breakdown)
# --------------------------------------------------------------------------- #
def entropy_per_bond(angles, edges):
    """Return per-bond stats AND the per-bin histogram for the full derivation."""
    a = ((np.asarray(angles, float) + 180.0) % 360.0) - 180.0
    counts, _ = np.histogram(a, bins=edges)
    N = int(counts.sum())
    result = dict(N=N, counts=counts, edges=edges)
    if N == 0:
        result.update(occupied=0, S_plugin=np.nan, S_corr=np.nan)
        return result
    p_all = counts / N
    nz = counts > 0
    p = p_all[nz]
    H_plugin = float(-np.sum(p * np.log(p)))             # nats
    m_hat = int(nz.sum())
    H_corr = H_plugin + (m_hat - 1) / (2.0 * N)          # Miller-Madow (nats)
    result.update(occupied=m_hat,
                  S_plugin=R_CAL * H_plugin,             # cal/mol/K
                  S_corr=R_CAL * H_corr,
                  p=p_all)
    return result


# --------------------------------------------------------------------------- #
#  Main
# --------------------------------------------------------------------------- #
def main():
    args = parse_args()
    sysdir = args.system.rstrip("/")
    prmtop = args.prmtop or f"{sysdir}/analysis_output/protein.top"
    traj = args.traj or f"{sysdir}/analysis_output/protein.nc"
    mol2 = args.mol2 or f"{sysdir}/mdout.antechamber/ligand.mol2"
    outdir = args.outdir or f"{sysdir}/analysis_output/dihedral_entropy"

    for label, path in [("prmtop", prmtop), ("traj", traj), ("mol2", mol2)]:
        if not os.path.exists(path):
            sys.exit(f"ERROR: {label} not found: {path}")
    os.makedirs(outdir, exist_ok=True)

    mol2_atoms, _, mol2_resname = parse_mol2(mol2)
    resname = args.resname or mol2_resname or "UNL"
    resid = args.resid if args.resid is not None else detect_resid(prmtop, resname, len(mol2_atoms))

    if 360.0 % args.binwidth > 1e-9:
        print(f"  [warn] 360 not divisible by binwidth {args.binwidth}; last bin may differ.")
    edges = np.arange(-180.0, 180.0 + args.binwidth / 2.0, args.binwidth)
    nbins = len(edges) - 1

    print("=" * 70)
    print(" Dihedral-histogram configurational entropy")
    print("=" * 70)
    print(f"  prmtop   : {prmtop}")
    print(f"  traj     : {traj}")
    print(f"  mol2     : {mol2}")
    print(f"  ligand   : residue {resid} ({resname})")
    print(f"  binning  : {nbins} bins of {args.binwidth} deg over [-180, 180]")
    print(f"  outdir   : {outdir}")

    # 1) rotatable bonds -> torsion quartets
    mol, names = build_mol(mol2)
    torsions, dropped = find_torsions(mol, names, heavy_only=not args.include_h_torsions)

    bonds_file = os.path.join(outdir, "rotatable_bonds.txt")
    with open(bonds_file, "w") as fh:
        fh.write("# Rotatable-bond torsions used for dihedral entropy\n")
        fh.write(f"# SMARTS: {ROT_SMARTS}\n")
        fh.write(f"# heavy_atom_torsions_only = {not args.include_h_torsions}\n")
        fh.write("# idx  a-b-c-d (atom names)          cpptraj mask\n")
        for k, t in enumerate(torsions, 1):
            na, nb, nc, nd = t["names"]
            mask = f":{resid}@{na} :{resid}@{nb} :{resid}@{nc} :{resid}@{nd}"
            fh.write(f"  d{k:<3d} {na}-{nb}-{nc}-{nd:<8s}   {mask}\n")
        if dropped:
            fh.write("\n# dropped bonds:\n")
            for b, c, why in dropped:
                fh.write(f"#   {b}-{c}: {why}\n")

    print(f"\n  rotatable bonds kept : {len(torsions)}")

    summary = os.path.join(outdir, "dihedral_entropy_summary.csv")
    per_bond = os.path.join(outdir, "dihedral_entropy_per_bond.csv")
    per_bin = os.path.join(outdir, "dihedral_entropy_per_bin.csv")

    if not torsions:
        with open(summary, "w") as fh:
            fh.write("system,n_bonds,S_total_plugin_cal_per_molK,"
                     "S_total_MM_cal_per_molK,TS_MM_kcal_per_mol,temperature_K\n")
            fh.write(f"{os.path.basename(sysdir)},0,0.0,0.0,0.0,{args.temp}\n")
        # still emit empty per-bond / per-bin so downstream is uniform
        open(per_bond, "w").write(
            "bond,a,b,c,d,N_frames,occupied_bins,S_plugin_cal_per_molK,S_MM_cal_per_molK\n")
        open(per_bin, "w").write(
            "bond,bin_index,bin_low_deg,bin_high_deg,count,fraction_p,neg_p_ln_p_nats\n")
        print("  Ligand has no heavy-atom rotatable bonds -> total dihedral entropy = 0.")
        print(f"  Wrote {summary}\n  Wrote {bonds_file}")
        return

    # 2) measure dihedrals
    angles_dat = os.path.join(outdir, "dihedral_angles.dat")
    cpptraj_in = os.path.join(outdir, "_dihedral.in")
    run_cpptraj(args.cpptraj, prmtop, traj, resid, torsions,
                args.nframes, angles_dat, cpptraj_in)

    data = np.loadtxt(angles_dat, comments="#")
    if data.ndim == 1:
        data = data.reshape(-1, 2)
    angle_cols = data[:, 1:]

    # 3-4) histogram + entropy per bond, plus the full per-bin derivation
    S_plugin_tot = S_corr_tot = 0.0
    fb = open(per_bond, "w")
    fbin = open(per_bin, "w")
    fb.write("bond,a,b,c,d,N_frames,occupied_bins,"
             "S_plugin_cal_per_molK,S_MM_cal_per_molK\n")
    fbin.write("bond,bin_index,bin_low_deg,bin_high_deg,count,fraction_p,neg_p_ln_p_nats\n")
    for k, t in enumerate(torsions, 1):
        st = entropy_per_bond(angle_cols[:, k - 1], edges)
        na, nb, nc, nd = t["names"]
        fb.write(f"d{k},{na},{nb},{nc},{nd},{st['N']},{st['occupied']},"
                 f"{st['S_plugin']:.4f},{st['S_corr']:.4f}\n")
        # per-bin rows (the Shannon derivation)
        counts = st["counts"]
        N = st["N"]
        for bi in range(len(counts)):
            c = int(counts[bi])
            p = c / N if N else 0.0
            term = -(p * np.log(p)) if p > 0 else 0.0
            fbin.write(f"d{k},{bi},{edges[bi]:.1f},{edges[bi+1]:.1f},{c},"
                       f"{p:.6f},{term:.6f}\n")
        S_plugin_tot += st["S_plugin"]
        S_corr_tot += st["S_corr"]
        flag = "  [frozen]" if st["occupied"] <= 1 else (
               "  [freely rotating]" if st["occupied"] >= 0.8 * nbins else "")
        print(f"    d{k} {na}-{nb}-{nc}-{nd}: S_MM={st['S_corr']:.3f} cal/mol/K "
              f"(occ {st['occupied']}/{nbins}, N={st['N']}){flag}")
    fb.close()
    fbin.close()

    # 5) totals + T*S
    TS_kcal = args.temp * S_corr_tot / 1000.0
    with open(summary, "w") as fh:
        fh.write("system,n_bonds,S_total_plugin_cal_per_molK,"
                 "S_total_MM_cal_per_molK,TS_MM_kcal_per_mol,temperature_K\n")
        fh.write(f"{os.path.basename(sysdir)},{len(torsions)},"
                 f"{S_plugin_tot:.4f},{S_corr_tot:.4f},{TS_kcal:.4f},{args.temp}\n")

    print("\n  " + "-" * 60)
    print(f"  TOTAL  S_MM = {S_corr_tot:.3f} cal/mol/K   (Miller-Madow corrected)")
    print(f"  T*S_MM @ {args.temp:.2f} K = {TS_kcal:.3f} kcal/mol")
    print("  " + "-" * 60)
    print(f"\n  Wrote:\n    {bonds_file}\n    {angles_dat}\n    {per_bond}\n    {per_bin}\n    {summary}")


if __name__ == "__main__":
    main()
