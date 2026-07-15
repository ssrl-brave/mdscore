#!/usr/bin/env python3
"""
get_energies.py

Extract the MMGBSA binding free energy (DELTA TOTAL) from an MMPBSA results
file and write "binding_energy <avg>\nstd <std>" to --out.

Usage:
    python get_energies.py --mmgbsa <FINAL_RESULTS_MMPBSA.dat> --out <avg_energies.dat>
"""
import argparse


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mmgbsa", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    avg, std = "N/A", "N/A"
    try:
        with open(args.mmgbsa) as fh:
            for line in fh:
                if line.startswith("DELTA TOTAL"):
                    parts = line.split()
                    avg, std = parts[2], parts[3]
                    break
    except FileNotFoundError:
        pass

    with open(args.out, "w") as fh:
        fh.write(f"binding_energy {avg}\nstd {std}\n")
    print(f"binding energy: {avg} +/- {std} kcal/mol")


if __name__ == "__main__":
    main()
