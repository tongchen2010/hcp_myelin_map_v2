#!/bin/bash
# Re-run all post-registration steps (04 myelin, 06 fs_LR resample, 07 BC, 08 BC->native, VTK).
#
# Use this after running 02b (FS-internal BBR T2 extraction) to refresh all downstream products.
# Surfaces (from recon-all step 02) are unchanged — only myelin values get updated since
# they depend on the T2 alignment.

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
DIR="$(dirname "$(readlink -f "$0")")"

echo "=========================================="
echo "Step 04: recompute myelin map"
echo "=========================================="
bash "$DIR/04_myelin_map.sh" "$SUBJECT"

echo
echo "=========================================="
echo "Step 05a: outlier correction (Glasser 2 SD)"
echo "=========================================="
python "$DIR/05_outlier_correction.py" "$SUBJECT"

echo
echo "=========================================="
echo "Step 06: native -> fs_LR 164k resample"
echo "=========================================="
# Wipe the old fs_LR_164k since we want fresh outputs
rm -rf "/media/tong/hdd_2/data/myelin_map/derivatives/myelin_map/${SUBJECT}/fs_LR_164k"
bash "$DIR/06_resample_to_fs_LR.sh" "$SUBJECT"

echo
echo "=========================================="
echo "Step 07: Conte69 reference-based BC"
echo "=========================================="
bash "$DIR/07_myelin_map_bc.sh" "$SUBJECT"

echo
echo "=========================================="
echo "Step 08: BC -> native mesh"
echo "=========================================="
bash "$DIR/08_resample_bc_to_native.sh" "$SUBJECT"

echo
echo "=========================================="
echo "Step 05b: export VTK with all updated maps"
echo "=========================================="
python "$DIR/05_export_vtk.py" "$SUBJECT"

echo
echo "=========================================="
echo "All downstream steps done."
echo "=========================================="
