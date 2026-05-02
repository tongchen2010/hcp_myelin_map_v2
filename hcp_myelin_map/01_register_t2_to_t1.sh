#!/bin/bash
# Step 1: Co-register T2 to T1 (rigid 6 DOF), then estimate sqrt(T1*T2) bias field.
#
# Inputs (under PROJECT_ROOT/rawdata/<subject>/):
#   <prefix>_MPRAGE_*.nii.gz
#   <prefix>_t2_spc_*.nii.gz
# Outputs (under PROJECT_ROOT/derivatives/myelin_map/<subject>/preproc/):
#   T1.nii.gz                 — copy of T1 (working space)
#   T2_to_T1.nii.gz           — T2 resampled into T1 space
#   T2_to_T1.mat              — flirt rigid xform
#   bias_field_sqrtT1T2.nii.gz — sqrt(T1*T2), proxy for receive bias
#   T1_restore.nii.gz, T2_restore.nii.gz  — bias-corrected T1 / T2 in T1 space

set -euo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
RAW="${PROJECT_ROOT}/rawdata/${SUBJECT}"
OUT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc"

mkdir -p "$OUT"

shopt -s nullglob
T1_CANDIDATES=("${RAW}"/*MPRAGE*.nii.gz)
T2_CANDIDATES=("${RAW}"/*t2_spc*.nii.gz "${RAW}"/*t2*spc*.nii.gz "${RAW}"/*T2*.nii.gz)
T1_RAW="${T1_CANDIDATES[0]:-}"
T2_RAW="${T2_CANDIDATES[0]:-}"
shopt -u nullglob

if [ -z "$T1_RAW" ] || [ -z "$T2_RAW" ]; then
    echo "ERROR: T1 or T2 not found in $RAW" >&2
    exit 1
fi

echo "[01] subject=${SUBJECT}"
echo "     T1 = $T1_RAW"
echo "     T2 = $T2_RAW"
echo "     out = $OUT"

# 1. Copy T1 as the working anatomical reference (no resampling)
cp "$T1_RAW" "$OUT/T1.nii.gz"

# 2. Rigid 6-DOF flirt: T2 -> T1
echo "[01.1] flirt T2 -> T1 (6 DOF)"
flirt -in "$T2_RAW" -ref "$OUT/T1.nii.gz" \
      -out "$OUT/T2_to_T1.nii.gz" \
      -omat "$OUT/T2_to_T1.mat" \
      -dof 6 \
      -cost normmi \
      -searchcost normmi \
      -interp spline

# 3. Bias field estimate via sqrt(T1*T2). This is the HCP trick (Glasser 2013).
#    The product cancels out tissue contrast (T1 has low CSF/high WM; T2 has high CSF/low WM
#    — they multiply to roughly the bias field with weak tissue dependence).
echo "[01.2] bias field = sqrt(T1 * T2_in_T1)"
fslmaths "$OUT/T1.nii.gz" -mul "$OUT/T2_to_T1.nii.gz" -sqrt -abs "$OUT/bias_field_sqrtT1T2.nii.gz" -odt float

# 4. Smooth the bias field (4mm sigma ~ 9mm FWHM) to suppress tissue-driven residuals,
#    then renormalize so its mean over brain ≈ 1 (so dividing doesn't change overall intensity scale).
echo "[01.3] smooth + renormalize bias field"
fslmaths "$OUT/bias_field_sqrtT1T2.nii.gz" -s 4 "$OUT/bias_field_sm.nii.gz"
# Quick brain-ish mask: any voxel with positive bias_field (effectively non-air).
# Use awk to strip whitespace from fslstats output, which fslmaths is strict about.
MEAN=$(fslstats "$OUT/bias_field_sm.nii.gz" -k "$OUT/bias_field_sm.nii.gz" -M | awk '{print $1}')
echo "     mean(bias_field over nonzero voxels) = $MEAN"
fslmaths "$OUT/bias_field_sm.nii.gz" -div $MEAN "$OUT/bias_field.nii.gz"
rm -f "$OUT/bias_field_sm.nii.gz" "$OUT/bias_field_sqrtT1T2.nii.gz"

# 5. Bias-corrected T1, T2
echo "[01.4] T1_restore = T1 / bias_field"
fslmaths "$OUT/T1.nii.gz"        -div "$OUT/bias_field.nii.gz" "$OUT/T1_restore.nii.gz"
fslmaths "$OUT/T2_to_T1.nii.gz"  -div "$OUT/bias_field.nii.gz" "$OUT/T2_restore.nii.gz"

echo "[01] done. Outputs:"
ls -la "$OUT"
