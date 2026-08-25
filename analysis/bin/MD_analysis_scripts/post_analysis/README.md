# post_analysis

Analysis run **after** the per-system `do_analysis` pipeline and **before** the ML models
(the ML lives in the parent `scripts/` folder). Roughly in workflow order:

**pocket definition → event aggregation → feature assembly → ranking**

---

## 1. Pocket definition

### `define_pocket_derek_least.py`  ← defined the 16 pocket residues (USED)
Derek's "least-contacts" pocket definition. From the aligned docked inlier poses it takes the
residues within a distance cutoff of the ligand and writes the reference pocket list
`pocket_residues.txt`. **This produced the 16 residues used everywhere downstream** (the `rf_`/`occ_`
ML features, aggregate_events, residue_subset_baseline).
- The file actually used was built at **3 Å** (see the header of the produced
  `/data/mansur/mac1_boltz_inliers/least_contacts/pocket_residues.txt`), overriding the 5 Å default.
- Dependencies: none (stdlib + numpy only).

### fpocket-related tools — NOT used for the final residues
All use the external **`fpocket`** binary; none were used to pick the final 16 residues (that was
`define_pocket_derek_least.py` only). Kept for reference. No local-script dependencies.
- **`characterize_pockets.py`** ("step1_fpocket") — fpocket once on the static protein → lists all
  cavities + per-residue depth. *Deps: fpocket + numpy.*
- **`identify_binding_pockets.py`** — fpocket + overlays docked poses → picks which cavity is the
  binding pocket (writes `binding_pockets.txt`). *Deps: fpocket + numpy.*
- **`pocket_tracker.py`** — fpocket on every trajectory frame → per-frame ligand occupancy.
  *Deps: fpocket + mdtraj + numpy; needs `--top` + `--traj`.*

Contrast: **characterize = list cavities · identify = pick the binding one · tracker = follow occupancy over time.**

---

## 2. Event aggregation

### `aggregate_events.py`
Collects every per-trial ProLIF event across all systems into master tables + one interactive HTML
dashboard. **Writes `all_events.csv`** (and `events_scored.csv`), which feed the feature build and the
ranking. Takes `--residues-file pocket_residues.txt` (the 16 residues) to mark pocket-engaging events.
- Dependencies: none (stdlib + pandas only).

---

## 3. Feature assembly (combine all systems → one table)

### `build_features_by_set.py`  ← current
Builds **two** feature tables, one per event set: `rich_features_gaussian.csv` and
`rich_features_bernoulli.csv` (event/energy features differ per set; nf_/ProLIF/mw/hac shared). Reads
the per-system `*_features_numeric.csv`, ProLIF outputs, `all_events.csv`, and `key_validation.csv`
(SMILES → mw/hac + LE/BEI). This is what the ML (`final_ml_430.py`) consumes.
- Dependencies: none (stdlib + numpy + pandas; rdkit for mw/hac).

### `1_build_features.py`  ← older
Earlier version that makes a single pooled `rich_features.csv` (Gaussian events only, not split).
Superseded by `build_features_by_set.py`; kept for reference.
- Dependencies: none (stdlib + numpy + pandas; rdkit).

---

## 4. Ranking (dG / LE / BEI + HTML)

### `residue_subset_baseline.py`
Derek's interpretable, **non-ML** ranking baseline. For every non-empty subset of the 16 pocket
residues, it restricts each system's events to those engaging the subset, takes the best engaging
event, and ranks all systems by an energy metric — counting how many of the top-N are true binders.
- Metrics: **dg** (best MM-GBSA ΔG), **le** = −ΔG/heavy-atoms, **bei** = −ΔG/(MW/1000).
- Outputs: `residue_subset_baseline.csv.gz` (subset × metric, bound@N / prec@N) +
  `residue_subset_baseline.html` (interactive top-N curves).
- Inputs (data, via args): `all_events.csv`, `rich_features.csv` (`--meta`), `pocket_residues.txt`.
- Dependencies: none (stdlib + numpy + pandas).

---

*(ML models — model comparison, the final ensemble, sweeps, feature importance, and all their HTML
reports — are in the parent `scripts/` folder, not here.)*
