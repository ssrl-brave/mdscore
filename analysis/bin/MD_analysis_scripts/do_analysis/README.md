# MD analysis pipeline (`do_analysis`)

Portable per-system molecular-dynamics analysis for the MAC-1 fragment project. Takes an Arup
`system_*` folder (protein + ligand + trajectories), organizes it, and produces **one feature
table per system** summarizing the MD across all 3 trials. Self-contained: every script here
resolves its helpers from this folder, so the bundle runs standalone.

> **Scope:** this pipeline stops at **per-system features**. It does NOT combine systems, rank
> fragments, or run ML — those are separate downstream steps.

---

## Entry point — `run_pipeline`

`run_pipeline` is the one command to use. It chains **map → find contacts → analyze**:
`map_system.sh` (organize/symlink the system) → `find_contact_residues.py` (pick contact residues
if no contacts CSV is given) → `do_analysis` (all the MD analysis).

### Single system (runs here, now)
```bash
bash run_pipeline <SYSTEM_FOLDER> <DEST> --contacts <contacts_summary.csv> [options]
```

### Every system in a parent folder (submits a SLURM array, one job per system)
```bash
bash run_pipeline <PARENT_FOLDER> <DEST> --contacts <CSV> --all --partition <NAME> [options]
```
If `--contacts` is omitted, contacts are computed per system after mapping (`--cutoff`, default 3.0 Å).

### Common options
- `--cores N` cores per system (= SLURM cpus-per-task AND ProLIF jobs) [4]
- `--partition NAME` SLURM partition (required for `--all`)
- `--systems-list FILE` (with `--all`) run only the systems listed in FILE
- passthrough to `do_analysis`: `--skip-gist --skip-dihedral --skip-event-mmgbsa --force`
  `--event-residues STR` / `--event-residues-file FILE` / `--event-mmgbsa-method gb|pb|both`

See `bash run_pipeline` (no args) or the header of each script for the full option list.

---

## What `do_analysis` does (per system, all 3 trials)
- Structural analysis (distances, RMSD/RMSF, H-bonds, water) per trial
- Ligand **dihedral (torsional) entropy** per trial
- **GIST** water thermodynamics (one trial, strided)
- **ProLIF** interaction fingerprints on every trial → **event detection** producing BOTH the
  **Gaussian** and **Bernoulli** event sets (+ event↔cluster association, Jaccard, dendrogram, HTML)
- Per-event **MM-GBSA/PB** on events that touch the pocket residues (both sets)
- **Combine** → `<system>_features.csv` (human-readable) + `<system>_features_numeric.csv` (for ML)

Distance/water residues and pocket residues are read from the contacts CSV / `--event-residues`,
not hardcoded. `do_analysis` is **resumable** — re-running skips finished steps (use `--force` to redo).

### Pocket residues for the per-event MM-GBSA (important)
do_analysis does **not** figure out the pocket itself — **you supply the pocket residues** on the
command line, and the per-event MM-GBSA only runs when you do:
```
--event-residues "ASP20;GLY46;VAL47;..."      # inline list, or
--event-residues-file pocket_residues.txt      # a file with the list
```
If neither is given, the event-MM-GBSA step is simply **off**.

- **In this project (Maher):** I passed the list on the command line — the 16 MAC-1 residues from
  `pocket_residues.txt` (produced by `define_pocket_derek_least.py`). Because do_analysis is
  resumable, this can be added on a later re-run to fill in only the MM-GBSA step.
- **For other users:** either pass **your own known pocket residues** (if you know your protein's
  site), **or** first find them with the **fpocket-based scripts in the `post_analysis/` folder**
  (`characterize_pockets.py` / `identify_binding_pockets.py`) or `define_pocket_derek_least.py`,
  then feed the resulting residue list back into do_analysis via `--event-residues-file`.

---

## Files in this folder
| file | role |
|---|---|
| `run_pipeline` | top-level driver (map → contacts → analyze; single or SLURM-array) |
| `map_system.sh` | symlink/reorganize a raw system into the `mdout.*` tree |
| `find_contact_residues.py` | pick ligand-contact residues from the trajectory |
| `do_analysis` | the per-system MD analysis (all steps above) |
| `combine_features.py` | assemble the per-system feature CSVs |
| `contacts_to_residues.py` | parse a contacts CSV into a residue list |
| `get_distance.py`, `get_hbond.py` | distance / H-bond steps |
| `dihedral_entropy.py` | ligand torsional entropy |
| `prolif_events.py` | ProLIF event detection (Gaussian + Bernoulli) |
| `run_prolif.py` | ProLIF interaction-fingerprint runner |
| `mmgbsa_events.py` + `mmpbsa.in` | per-event MM-GBSA/PB scoring |
| `run_gist.sh` | GIST water thermodynamics (generates its analyze/score scripts internally) |
| `environment.yml` | conda environment |

---

## Requirements
- **`environment.yml`** — the conda environment for this pipeline. It is named **`mdpipe`**
  (`name: mdpipe` at the top of the file). Create and activate it before running:
  ```bash
  conda env create -f environment.yml      # creates the "mdpipe" env
  conda activate mdpipe
  ```
  (The `prefix:` line in the file points at `/home/mansur/.conda/envs/mdpipe` — that's my machine;
  conda ignores it and installs into your own env location.)
  It provides the Amber tools (`cpptraj`, `MMPBSA.py`, `ante-MMPBSA.py`) plus `mdtraj`, `rdkit`,
  `numpy`, `pandas`. Activate it before running; SLURM jobs inherit it.
- ProLIF needs its own environment (see `run_prolif.py`).

---

## Output
Per system, in `<DEST>/system_*_mapped/analysis_output/`:
- `<system>_features.csv` — human-readable (two tables)
- `<system>_features_numeric.csv` — flat numeric table (what downstream ML consumes)
- per-trial ProLIF / event / MM-GBSA / GIST outputs, plus `logs/`

To go further (combine all systems → one table → rank/ML) use the downstream scripts in the parent
`scripts/` folder (`build_features_by_set.py`, `final_ml_430.py`) — not part of this bundle.
