#!/usr/bin/env python3
"""
get_hbond.py

Count protein-ligand hydrogen bonds in ONE structure (the top cluster
representative PDB), using mdtraj's Baker-Hubbard criterion. Writes
"<pdb> <count>" to --out.

Usage:
    python get_hbond.py --pdb <unique.c0.pdb> --out <hbond_counts.txt>
"""
import argparse

import mdtraj as md


def count_hbonds(pdb_path):
    traj = md.load(pdb_path)
    hbonds = md.baker_hubbard(traj, freq=0.2, periodic=False)
    top = traj.topology
    prot = {a.index for a in top.atoms if a.residue.is_protein}
    lig = {a.index for a in top.atoms if not a.residue.is_protein}
    return sum(1 for hb in hbonds
               if (hb[0] in prot and hb[2] in lig) or (hb[0] in lig and hb[2] in prot))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    n = count_hbonds(args.pdb)
    with open(args.out, "w") as fh:
        fh.write(f"{args.pdb} {n}\n")
    print(f"{args.pdb}: {n} protein-ligand H-bonds")


if __name__ == "__main__":
    main()
