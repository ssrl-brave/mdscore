#!/usr/bin/env python3
"""
find_contact_residues.py

Scans every 'system_*' folder in the CURRENT directory. In each, reads
complex_solvated.pdb and finds all protein residues that have ANY atom within
--cutoff Angstrom (default 3.0) of ANY atom of the ligand (residue 168, UNL).

Outputs two CSV files inside a 'Ligand_residue_contacts/' folder (created if
missing):
  1. contacts_per_system.csv  - one row per system, listing its contact residues
  2. contacts_summary.csv      - each unique contact residue and how many systems
                                 it appears in (sorted most-common first)

No paths are hard-coded. Run from the folder that contains the system_* folders:
  python find_contact_residues.py [scan_dir] [output_parent_dir]

  scan_dir           - folder to scan for system_* dirs        (default: current dir)
  output_parent_dir  - parent for the auto-created             (default: current dir)
                       'Ligand_residue_contacts/' output folder
"""

import os
import glob
import csv
import argparse
from collections import Counter

import mdtraj as md

_ap = argparse.ArgumentParser(
    description="Find protein residues within a cutoff of the ligand across "
                "system_* folders.")
_ap.add_argument("scan_dir", nargs="?", default=".",
                 help="folder to scan for system_* dirs (default: current dir)")
_ap.add_argument("out_parent", nargs="?", default=".",
                 help="parent for the auto-created Ligand_residue_contacts/ folder")
_ap.add_argument("--contact-distance", "--cutoff", dest="cutoff", type=float,
                 default=3.0,
                 help="ligand-to-residue contact distance in Angstrom: a residue "
                      "is a contact if any atom is within this distance of the "
                      "ligand (default: 3.0). '--cutoff' is a legacy alias.")
_ap.add_argument("--lig-resseq", type=int, default=168, help="ligand residue number")
_ap.add_argument("--lig-resname", default="UNL", help="ligand residue name")
_ap.add_argument("--system-dir", default=None,
                 help="process a SINGLE system directory (finds complex_solvated.pdb "
                      "at its top level or under mdout.tleap/) instead of scanning "
                      "scan_dir for system_* folders")
_args = _ap.parse_args()

SCAN_DIR = _args.scan_dir
SYSTEM_DIR = _args.system_dir
OUT_PARENT = _args.out_parent
OUT_DIR = os.path.join(OUT_PARENT, "Ligand_residue_contacts")


def find_pdb(sysdir):
    """Locate complex_solvated.pdb at the top level or under mdout.tleap/."""
    for cand in (os.path.join(sysdir, PDB_NAME),
                 os.path.join(sysdir, "mdout.tleap", PDB_NAME)):
        if os.path.isfile(cand):
            return cand
    return None

# ---- settings ----
LIG_RESSEQ = _args.lig_resseq       # ligand residue number
LIG_RESNAME = _args.lig_resname     # ligand residue name
CUTOFF_A = _args.cutoff             # cutoff in Angstrom
CUTOFF_NM = CUTOFF_A / 10.0         # mdtraj uses nm
PDB_NAME = "complex_solvated.pdb"
# ------------------


def contact_residues(pdb_path):
    """Return a sorted list of (resSeq, resName) for protein residues within
    CUTOFF of the ligand. Atom-to-atom minimum distance."""
    traj = md.load(pdb_path)
    top = traj.topology

    # ligand atom indices (by resSeq, falling back to resname)
    lig_atoms = [a.index for a in top.atoms
                 if a.residue.resSeq == LIG_RESSEQ or a.residue.name == LIG_RESNAME]
    if not lig_atoms:
        return None  # no ligand found

    lig_set = set(lig_atoms)

    # candidate protein residues (everything that is not the ligand)
    residues = [r for r in top.residues
                if not (r.resSeq == LIG_RESSEQ or r.name == LIG_RESNAME)]

    contacts = []
    lig_xyz = traj.xyz[0, lig_atoms, :]  # ligand coordinates (nm)

    import numpy as np
    for r in residues:
        res_atoms = [a.index for a in r.atoms]
        res_xyz = traj.xyz[0, res_atoms, :]
        # min atom-atom distance between this residue and the ligand
        # (compute pairwise distances; residues are small so this is cheap)
        diff = res_xyz[:, None, :] - lig_xyz[None, :, :]
        dmin = np.sqrt((diff ** 2).sum(axis=2)).min()
        if dmin <= CUTOFF_NM:
            contacts.append((r.resSeq, r.name))

    # sort by residue number
    contacts.sort(key=lambda x: x[0])
    return contacts


def main():
    if SYSTEM_DIR:
        system_dirs = [os.path.abspath(SYSTEM_DIR)]
    else:
        system_dirs = sorted(d for d in glob.glob(os.path.join(SCAN_DIR, "system_*"))
                             if os.path.isdir(d))
    if not system_dirs:
        print("No system_* folders found in the scan directory.")
        return
    print(f"Contact cutoff: {CUTOFF_A} Angstrom  (ligand {LIG_RESNAME}{LIG_RESSEQ})")

    per_system_rows = []
    residue_counter = Counter()      # counts how many systems each residue appears in
    residue_names = {}               # resSeq -> resName (for the summary)

    for sysdir in system_dirs:
        pdb_path = find_pdb(sysdir)
        if not pdb_path:
            print(f"  (skip) {sysdir}: no {PDB_NAME}")
            per_system_rows.append((sysdir, "NO PDB FOUND"))
            continue

        try:
            contacts = contact_residues(pdb_path)
        except Exception as e:
            print(f"  (error) {sysdir}: {e}")
            per_system_rows.append((sysdir, f"ERROR: {e}"))
            continue

        if contacts is None:
            print(f"  (skip) {sysdir}: no ligand (resid {LIG_RESSEQ}/{LIG_RESNAME}) found")
            per_system_rows.append((sysdir, "NO LIGAND FOUND"))
            continue

        # build a readable list like "ASP40, HIS41, ..."
        res_strings = [f"{name}{seq}" for seq, name in contacts]
        per_system_rows.append((sysdir, ", ".join(res_strings)))
        print(f"  {sysdir}: {len(contacts)} contact residues")

        # tally for the summary
        for seq, name in contacts:
            residue_counter[seq] += 1
            residue_names[seq] = name

    # ---- make the output folder ----
    os.makedirs(OUT_DIR, exist_ok=True)
    per_system_path = os.path.join(OUT_DIR, "contacts_per_system.csv")
    summary_path = os.path.join(OUT_DIR, "contacts_summary.csv")

    # ---- write per-system CSV ----
    with open(per_system_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["System", f"Contact_residues_within_{CUTOFF_A}A"])
        for sysname, residues in per_system_rows:
            w.writerow([sysname, residues])

    # ---- write summary CSV (each residue once, with system count) ----
    with open(summary_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Residue", "Residue_number", "Num_systems_present"])
        # sort by how many systems it appears in (most common first)
        for seq, count in sorted(residue_counter.items(), key=lambda x: (-x[1], x[0])):
            w.writerow([f"{residue_names[seq]}{seq}", seq, count])

    print()
    print(f"Scanned {len(system_dirs)} system folders.")
    print(f"Wrote: {per_system_path}  and  {summary_path}")


if __name__ == "__main__":
    main()
