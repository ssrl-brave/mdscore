#!/usr/bin/env python3
"""
get_distance.py

Average ligand-to-contact-residue distance for ONE structure (PDB).

For each contact residue, compute the minimum distance from any of its atoms to
the ligand centre-of-mass, then average those minima over all contact residues.
Result is written (in nm) as "<pdb>\t<avg_distance>" to --out.

The contact residues are read from a contacts_summary.csv (see
contacts_to_residues.py) -- NOT hardcoded. Works for both the post-MD cluster
representative (feature 'Distance') and the docked pose (feature
'Docked_distance'); only the input PDB differs.

Usage:
    python get_distance.py --pdb <structure.pdb> \
                           --contacts <contacts_summary.csv> \
                           --out <out.txt> \
                           [--lig-resname UNL] [--min-systems 1]
"""
import argparse
import sys

import numpy as np
import mdtraj as md

from contacts_to_residues import load_residue_numbers


def avg_distance(pdb_path, residue_numbers, lig_resname):
    pdb = md.load(pdb_path)
    top = pdb.topology

    residue_indices = [r.index for r in top.residues if r.resSeq in residue_numbers]

    lig_atoms = top.select(f"resname {lig_resname}")
    if len(lig_atoms) == 0:
        return None  # no ligand

    lig_com = md.compute_center_of_mass(pdb.atom_slice(lig_atoms))[0]

    closest = []
    for ri in residue_indices:
        atoms = [a.index for a in top.atoms if a.residue.index == ri]
        if not atoms:
            continue
        pos = pdb.xyz[0, atoms, :]
        closest.append(float(np.min(np.linalg.norm(pos - lig_com, axis=1))))

    if not closest:
        return float("nan")
    return float(np.mean(closest))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True, help="structure to measure")
    ap.add_argument("--contacts", required=True, help="contacts_summary.csv")
    ap.add_argument("--out", required=True, help="output text file")
    ap.add_argument("--lig-resname", default="UNL", help="ligand residue name")
    ap.add_argument("--min-systems", type=int, default=1,
                    help="residue must appear in >= this many systems")
    args = ap.parse_args()

    residues = load_residue_numbers(args.contacts, args.min_systems)
    if not residues:
        sys.exit(f"ERROR: no residues from {args.contacts}")

    d = avg_distance(args.pdb, residues, args.lig_resname)
    if d is None:
        sys.exit(f"ERROR: no ligand (resname {args.lig_resname}) in {args.pdb}")

    with open(args.out, "w") as fh:
        fh.write(f"{args.pdb}\t{d:.3f}\n")
    print(f"{args.pdb}: avg distance over {len(residues)} contact residues = {d:.3f} nm")


if __name__ == "__main__":
    main()
