#!/usr/bin/env python3
"""
combine_features.py

Assemble the per-system results into TWO CSV files:

  <system>_features.csv          human-readable, TWO stacked tables:
     Table 1 (original a-l analysis): rows Trial 1 / Trial 2 / Trial 3 / mean +/- SD
        cols: Distance, Docked_distance, Avg_Energy, Hbond, RMSD_Top,
              RMSD_Mean, RMSD_Std, RMSF_Mean, RMSF_Std, Water_Mean, Water_Std
     Table 2a (dihedral entropy, per trial + mean +/- SD)
     Table 2b (GIST water thermodynamics, single value -- 1 trial, strided)

  <system>_features_numeric.csv  ONE flat numeric row per system (no +/- text),
     for downstream ML: every feature as <feat>_t1/_t2/_t3/_mean/_sd, plus the
     dihedral and (single-value) GIST numbers.

mean +/- SD is computed across the 3 trials for EVERY column (including the
_Std columns). SD is the SAMPLE standard deviation (ddof=1); with only 3 values
it is a rough estimate.

Expected layout under --out-dir:
  docked_distances.txt                          (shared, all trials identical)
  trial_<t>/avg_distances.txt
  trial_<t>/avg_energies.dat
  trial_<t>/hbond_counts.txt
  trial_<t>/lig_clustering_rmsd.out
  trial_<t>/lig_rmsd.out
  trial_<t>/rmsf.out
  trial_<t>/water.dat
  trial_<t>/dihedral_entropy/dihedral_entropy_summary.csv
  gist/final_results_gist_water.txt             (single GIST run)
"""
import argparse
import csv
import os
import re

import numpy as np

TOP_FEATURES = ["Distance", "Docked_distance", "Avg_Energy", "Hbond", "RMSD_Top",
                "RMSD_Mean", "RMSD_Std", "RMSF_Mean", "RMSF_Std",
                "Water_Mean", "Water_Std"]


# --------------------------------------------------------------------------- #
#  small file readers
# --------------------------------------------------------------------------- #
def first_val(path, col=1):
    try:
        with open(path) as fh:
            for line in fh:
                if not line.startswith("#") and line.strip():
                    return float(line.split()[col])
    except Exception:
        return np.nan
    return np.nan


def all_vals(path, col=1):
    vals = []
    try:
        with open(path) as fh:
            for line in fh:
                if not line.startswith("#") and line.strip():
                    try:
                        vals.append(float(line.split()[col]))
                    except (ValueError, IndexError):
                        pass
    except Exception:
        pass
    return vals


def sample_mean_sd(values):
    v = np.array([x for x in values if x is not None and not np.isnan(x)], float)
    if v.size == 0:
        return np.nan, np.nan
    if v.size == 1:
        return float(v[0]), 0.0
    m = float(np.mean(v))
    s = float(np.std(v, ddof=1))
    # snap floating-point noise to 0 (e.g. identical values give ~1e-15, not 0)
    if s < 1e-9 * max(1.0, abs(m)):
        s = 0.0
    return m, s


# --------------------------------------------------------------------------- #
#  per-trial top-table features
# --------------------------------------------------------------------------- #
def top_features_for_trial(out_dir, t, docked_distance_A):
    d = os.path.join(out_dir, f"trial_{t}")
    row = {}
    row["Distance"]        = first_val(os.path.join(d, "avg_distances.txt")) * 10.0
    row["Docked_distance"] = docked_distance_A                    # shared across trials
    row["Avg_Energy"]      = first_val(os.path.join(d, "avg_energies.dat"))
    row["Hbond"]           = first_val(os.path.join(d, "hbond_counts.txt"))
    row["RMSD_Top"]        = first_val(os.path.join(d, "lig_clustering_rmsd.out"))
    rmsd = all_vals(os.path.join(d, "lig_rmsd.out"))
    row["RMSD_Mean"] = np.mean(rmsd) if rmsd else np.nan
    row["RMSD_Std"]  = np.std(rmsd, ddof=1) if len(rmsd) > 1 else (0.0 if rmsd else np.nan)
    rmsf = all_vals(os.path.join(d, "rmsf.out"))
    row["RMSF_Mean"] = np.mean(rmsf) if rmsf else np.nan
    row["RMSF_Std"]  = np.std(rmsf, ddof=1) if len(rmsf) > 1 else (0.0 if rmsf else np.nan)
    water = all_vals(os.path.join(d, "water.dat"))
    row["Water_Mean"] = np.mean(water) if water else np.nan
    row["Water_Std"]  = np.std(water, ddof=1) if len(water) > 1 else (0.0 if water else np.nan)
    return row


def dihedral_for_trial(out_dir, t):
    """Return (n_bonds, S_total_MM cal/mol/K, TS_MM kcal/mol) for one trial."""
    p = os.path.join(out_dir, f"trial_{t}", "dihedral_entropy",
                     "dihedral_entropy_summary.csv")
    try:
        with open(p, newline="") as fh:
            rows = list(csv.DictReader(fh))
        if rows:
            r = rows[0]
            return (float(r["n_bonds"]),
                    float(r["S_total_MM_cal_per_molK"]),
                    float(r["TS_MM_kcal_per_mol"]))
    except Exception:
        pass
    return (np.nan, np.nan, np.nan)


def gist_features(out_dir):
    """Parse the single GIST result file -> dict of 4 features (or NaN)."""
    p = os.path.join(out_dir, "gist", "final_results_gist_water.txt")
    vals = {"Displaceable_count": np.nan, "Displaceable_sumdG": np.nan,
            "Conserved_count": np.nan, "Conserved_sumdG": np.nan}
    keys = list(vals)
    try:
        nums = []
        with open(p) as fh:
            for line in fh:
                if ":" in line:
                    m = re.search(r":\s*([+-]?\d+(?:\.\d+)?)", line)
                    if m:
                        nums.append(float(m.group(1)))
        for k, v in zip(keys, nums):
            vals[k] = v
    except Exception:
        pass
    return vals


# --------------------------------------------------------------------------- #
#  formatting
# --------------------------------------------------------------------------- #
def g(v):
    return "" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.4g}"


def pm(m, s):
    if np.isnan(m):
        return ""
    return f"{m:.4g} ± {s:.3g}"


# --------------------------------------------------------------------------- #
#  main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", required=True, help="system name (top-left cell)")
    ap.add_argument("--out-dir", required=True, help="analysis output folder")
    ap.add_argument("--trials", type=int, default=3)
    args = ap.parse_args()

    out_dir = args.out_dir
    trials = list(range(1, args.trials + 1))

    docked_A = first_val(os.path.join(out_dir, "docked_distances.txt")) * 10.0

    # ---- top table ----
    top_rows = {t: top_features_for_trial(out_dir, t, docked_A) for t in trials}
    top_stats = {f: sample_mean_sd([top_rows[t][f] for t in trials]) for f in TOP_FEATURES}

    # ---- dihedral (per trial) ----
    dih = {t: dihedral_for_trial(out_dir, t) for t in trials}
    dih_nbonds = sample_mean_sd([dih[t][0] for t in trials])
    dih_S      = sample_mean_sd([dih[t][1] for t in trials])
    dih_TS     = sample_mean_sd([dih[t][2] for t in trials])

    # ---- GIST (single) ----
    gist = gist_features(out_dir)

    # =====================================================================
    #  human-readable CSV
    # =====================================================================
    human = os.path.join(out_dir, f"{args.system}_features.csv")
    with open(human, "w", newline="") as fh:
        w = csv.writer(fh)

        # ---- Table 1 : original a-l analysis (Trial 1/2/3 / mean +/- SD) ----
        w.writerow([args.system] + TOP_FEATURES)
        for t in trials:
            w.writerow([f"Trial {t}"] + [g(top_rows[t][f]) for f in TOP_FEATURES])
        w.writerow(["mean ± SD"] + [pm(*top_stats[f]) for f in TOP_FEATURES])

        # ---- Gist Features (single value: 1 trial, strided) ----
        for _ in range(3):
            w.writerow([])
        w.writerow(["Gist Features"])
        w.writerow(["", "Displaceable_count", "Displaceable_sumdG (kcal/mol)",
                    "Conserved_count", "Conserved_sumdG (kcal/mol)"])
        w.writerow(["value", g(gist["Displaceable_count"]), g(gist["Displaceable_sumdG"]),
                    g(gist["Conserved_count"]), g(gist["Conserved_sumdG"])])

        # ---- Dihedral Entropy (per trial + mean +/- SD) ----
        for _ in range(3):
            w.writerow([])
        w.writerow(["Dihedral Entropy"])
        w.writerow(["", "n_bonds", "S_total (cal/mol/K)", "T*S (kcal/mol)"])
        for t in trials:
            w.writerow([f"Trial {t}", g(dih[t][0]), g(dih[t][1]), g(dih[t][2])])
        w.writerow(["mean ± SD", pm(*dih_nbonds), pm(*dih_S), pm(*dih_TS)])

    # =====================================================================
    #  numeric CSV (one flat row, no +/- text)
    # =====================================================================
    numeric = os.path.join(out_dir, f"{args.system}_features_numeric.csv")
    header, rowvals = ["System"], [args.system]
    # top features: per-trial + mean + sd
    for f in TOP_FEATURES:
        for t in trials:
            header.append(f"{f}_t{t}"); rowvals.append(top_rows[t][f])
        m, s = top_stats[f]
        header += [f"{f}_mean", f"{f}_sd"]; rowvals += [m, s]
    # dihedral
    for name, per_trial, stat in [
        ("Dihedral_nbonds", [dih[t][0] for t in trials], dih_nbonds),
        ("Dihedral_S_cal_per_molK", [dih[t][1] for t in trials], dih_S),
        ("Dihedral_TS_kcal_per_mol", [dih[t][2] for t in trials], dih_TS),
    ]:
        for t, val in zip(trials, per_trial):
            header.append(f"{name}_t{t}"); rowvals.append(val)
        header += [f"{name}_mean", f"{name}_sd"]; rowvals += [stat[0], stat[1]]
    # gist (single)
    for k in ["Displaceable_count", "Displaceable_sumdG",
              "Conserved_count", "Conserved_sumdG"]:
        header.append(f"GIST_{k}"); rowvals.append(gist[k])

    with open(numeric, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerow(["" if (isinstance(v, float) and np.isnan(v)) else v for v in rowvals])

    print(f"Wrote:\n  {human}\n  {numeric}")


if __name__ == "__main__":
    main()
