#!/bin/bash
# map_all_trials.sh
# Reorganize Arup's flat system output into the mdscore/bin README tree
# structure, using SYMLINKS (no data copied). Maps ALL trials (trial_1,
# trial_2, trial_3, ...), each into its own trial_N/mdout.* subtree.
#
# No absolute paths are hard-coded: pass source and destination on the
# command line.
#
# Usage:
#   bash map_all_trials.sh  <source_system_folder>  <destination_folder>
#
# Example:
#   bash map_all_trials.sh  ./system_AliceBlue_Goldfinch  /data/mansur
#
# The destination gets a subfolder named after the source system, e.g.
#   /data/mansur/system_AliceBlue_Goldfinch/

set -e

SRC=$1   # Arup's system folder (source)
DEST=$2  # your destination parent folder

# --- basic checks ---
if [ -z "$SRC" ] || [ -z "$DEST" ]; then
    echo "ERROR: need two arguments."
    echo "Usage: bash map_all_trials.sh <source_system_folder> <destination_folder>"
    exit 1
fi
if [ ! -d "$SRC" ]; then
    echo "ERROR: source folder does not exist: $SRC"
    exit 1
fi

SRC=$(realpath "$SRC")
SYSTEM_NAME=$(basename "$SRC")
MAPPED_NAME="${SYSTEM_NAME}_mapped"

# put everything under DEST/<system_name>_mapped so DEST can hold many systems
mkdir -p "$DEST/$MAPPED_NAME"
DEST=$(realpath "$DEST/$MAPPED_NAME")

# refuse to clobber an existing mapping for THIS system
if [ -n "$(ls -A "$DEST" 2>/dev/null)" ]; then
    echo "ERROR: this system already exists and is not empty: $DEST"
    echo "Remove it first (rm -rf $DEST) if you want a fresh run."
    exit 1
fi

echo "Mapping $SRC  ->  $DEST"
echo

# helper: symlink a file into a target subfolder IF the file exists.
# $1 = full path to source file, $2 = destination subfolder (relative to DEST)
link_if_exists () {
    local srcfile="$1"
    local subdir="$2"
    if [ -e "$srcfile" ]; then
        mkdir -p "$DEST/$subdir"
        ln -s "$srcfile" "$DEST/$subdir/$(basename "$srcfile")"
        echo "  linked: $subdir/$(basename "$srcfile")"
    else
        echo "  (skip, not present): $(basename "$srcfile")  -> would go in $subdir"
    fi
}

# ============================================================
# SYSTEM-LEVEL PREP STAGES (shared, done once, from SRC top level)
# ============================================================

# ===== mdout.antechamber  (ligand atom typing / charges) =====
echo "[mdout.antechamber]"
for f in ANTECHAMBER_AC.AC ANTECHAMBER_AC.AC0 ANTECHAMBER_AM1BCC.AC \
         ANTECHAMBER_AM1BCC_PRE.AC ANTECHAMBER_BOND_TYPE.AC ANTECHAMBER_BOND_TYPE.AC0 \
         ATOMTYPE.INF ligand.mol2 sqm.in sqm.out sqm.pdb; do
    link_if_exists "$SRC/$f" "mdout.antechamber"
done

# ===== mdout.parmchk2  (ligand parameter fix-up) =====
echo "[mdout.parmchk2]"
link_if_exists "$SRC/ligand.frcmod" "mdout.parmchk2"

# ===== mdout.tleap  (build solvated complex) =====
echo "[mdout.tleap]"
for f in complex_solvated.inpcrd complex_solvated.pdb complex_solvated.prmtop \
         leap.log ligand.lib ligand.prmtop ligand.rst7; do
    link_if_exists "$SRC/$f" "mdout.tleap"
done

# ===== mdout.parmed  (hydrogen mass repartition) =====
echo "[mdout.parmed]"
link_if_exists "$SRC/system_hmass.top" "mdout.parmed"

# ===== mdout.min  (minimization) =====
echo "[mdout.min]"
for f in min1.mdinfo min1.out min1.rst min2.mdinfo min2.out min2.rst; do
    link_if_exists "$SRC/$f" "mdout.min"
done

# ===== top-level input PDBs =====
echo "[top level]"
link_if_exists "$SRC/boltz_lig_mod.pdb" "."
link_if_exists "$SRC/receptor_boltz.pdb" "."

# ============================================================
# PER-TRIAL STAGES (heat / npt / md) for EVERY trial_* found
# ============================================================
shopt -s nullglob
trial_count=0
for TRIAL in "$SRC"/trial_*; do
    [ -d "$TRIAL" ] || continue
    TNAME=$(basename "$TRIAL")   # e.g. trial_1
    trial_count=$((trial_count + 1))
    echo
    echo "==== $TNAME ===="

    # ----- heat (heating) -----
    echo "[$TNAME/mdout.heat]"
    for f in heat.mdinfo heat.nc heat.out heat.rst; do
        link_if_exists "$TRIAL/$f" "$TNAME/mdout.heat"
    done

    # ----- npt (equilibration) -----
    echo "[$TNAME/mdout.npt]"
    for f in mdcrd npt1.mdinfo npt1.nc npt1.out npt1.rst npt1_cpu.out \
             npt2.mdinfo npt2.nc npt2.out npt2.rst npt_cpu.mdinfo npt_cpu.rst; do
        link_if_exists "$TRIAL/$f" "$TNAME/mdout.npt"
    done

    # ----- md (production MD) -----
    echo "[$TNAME/mdout.md]"
    for f in md.mdinfo md.nc md.out md.rst; do
        link_if_exists "$TRIAL/$f" "$TNAME/mdout.md"
    done
    # periodic md.rst_* checkpoints
    for f in "$TRIAL"/md.rst_*; do
        link_if_exists "$f" "$TNAME/mdout.md"
    done
done
shopt -u nullglob

echo
echo "Done. Mapped $trial_count trial(s) at: $DEST"
echo "All entries are symlinks back to the source data; nothing was copied."
