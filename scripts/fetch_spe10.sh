#!/usr/bin/env bash
# scripts/fetch_spe10.sh
# Fetches the public SPE10 Model 2 permeability/porosity dataset
# (Christie & Blunt, SPE 2001) used as the "real geology" test case
# in the reservoir_3d epic (#56). Data is not committed to the repo.
#
# Grid: 60 x 220 x 85 cells (Tarbert formation: layers 1-35,
# channelized Upper-Ness formation: layers 36-85)
# Source: https://www.spe.org/web/csp/datasets/set02.htm

set -euo pipefail

DATA_URL="https://www.spe.org/web/csp/datasets/por_perm_case2a.zip"
DEST_DIR="${1:-data/spe10}"

mkdir -p "$DEST_DIR"
cd "$DEST_DIR"

if [[ -f spe_perm.dat && -f spe_phi.dat ]]; then
    echo "SPE10 data already present in $DEST_DIR, skipping download."
    exit 0
fi

echo "Fetching SPE10 Model 2 dataset from $DATA_URL ..."
wget -q --show-progress "$DATA_URL" -O por_perm_case2a.zip

echo "Unzipping..."
unzip -o por_perm_case2a.zip

echo "Done. Files present:"
ls -la spe_phi.dat spe_perm.dat
