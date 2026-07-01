#!/bin/bash
# link_system.sh
# Make a folder of YOUR OWN that points to Arup's MD data using soft links.
# Arup's data is never touched or copied.
#
# Usage:
#   bash link_system.sh  <source_system_folder>  <destination_folder>
#
# Example:
#   bash link_system.sh \
#     /data/brave/arup_MD_sims/system_AliceBlue_Goldfinch \
#     /data/mansur/AliceBlue

set -e   # stop immediately if anything goes wrong

SRC=$1   # Arup's system folder (the source)
DEST=$2  # your new folder (the destination)

# --- basic checks ---
if [ -z "$SRC" ] || [ -z "$DEST" ]; then
    echo "ERROR: need two arguments."
    echo "Usage: bash link_system.sh <source_system_folder> <destination_folder>"
    exit 1
fi

if [ ! -d "$SRC" ]; then
    echo "ERROR: source folder does not exist: $SRC"
    exit 1
fi

# use the absolute path of the source so links always work
SRC=$(realpath "$SRC")

# get the system name (e.g. system_AliceBlue_Goldfinch) from the source path
SYSTEM_NAME=$(basename "$SRC")

# refuse only if THIS system's subfolder already exists (so MD_Arup can hold many systems)
if [ -e "$DEST/$SYSTEM_NAME" ]; then
    echo "ERROR: this system already exists: $DEST/$SYSTEM_NAME"
    echo "Remove it first (rm -rf $DEST/$SYSTEM_NAME) if you want a fresh run, then try again."
    exit 1
fi

# --- make YOUR real folder, with a subfolder named after the system ---
mkdir -p "$DEST/$SYSTEM_NAME"
DEST="$DEST/$SYSTEM_NAME"
DEST=$(realpath "$DEST")
echo "Created your folder: $DEST"

# --- put one soft link inside it for each item in Arup's folder ---
count=0
for item in "$SRC"/*; do
    name=$(basename "$item")
    ln -s "$item" "$DEST/$name"
    count=$((count + 1))
done

echo "Done. Created $count soft links in $DEST"
echo "These point back to Arup's data; his files were not touched or copied."
