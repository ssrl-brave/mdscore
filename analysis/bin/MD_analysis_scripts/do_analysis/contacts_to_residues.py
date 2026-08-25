#!/usr/bin/env python3
"""
contacts_to_residues.py

Read a contacts_summary.csv (produced by find_contact_residues.py) and print a
comma-separated list of PROTEIN residue numbers to stdout, e.g.:

    40,45,46,47,48,...

- Excludes water rows (HOH / WAT) and the header row (identified by content,
  because spreadsheet-sorting can move the header anywhere and blank its first
  cell -- so we filter on the presence of 'Residue_number', not on position).
- Optional --min-systems N keeps only residues seen in at least N systems
  (the 3rd column, Num_systems_present). Default 1 = keep all.

Usage:
    python contacts_to_residues.py <contacts_summary.csv> [--min-systems N]
"""
import argparse
import csv
import sys


def load_residue_numbers(path, min_systems=1):
    nums = []
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row or len(row) < 3:
                continue
            resid_field, resnum_field, nsys_field = row[0], row[1], row[2]
            # skip the header row wherever it sits
            if "Residue_number" in (resid_field, resnum_field, nsys_field):
                continue
            # skip water
            if resid_field.strip().upper().startswith(("HOH", "WAT")):
                continue
            try:
                resnum = int(resnum_field)
                nsys = int(nsys_field)
            except ValueError:
                continue
            if nsys >= min_systems:
                nums.append(resnum)
    return sorted(set(nums))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("contacts_csv", help="path to contacts_summary.csv")
    ap.add_argument("--min-systems", type=int, default=1,
                    help="keep residues present in >= this many systems (default 1)")
    args = ap.parse_args()

    nums = load_residue_numbers(args.contacts_csv, args.min_systems)
    if not nums:
        sys.exit(f"ERROR: no protein residues parsed from {args.contacts_csv}")
    print(",".join(str(n) for n in nums))


if __name__ == "__main__":
    main()
