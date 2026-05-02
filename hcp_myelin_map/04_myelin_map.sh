#!/bin/bash
# Step 4: Compute the cortical myelin map.
#
# Algorithm extracted from HCP's CreateMyelinMaps.sh (lines 222-225). The math:
#
#   1. T1/T2 ratio, masked to the cortical ribbon       — proxy for myelin density
#      (high myelin → fast T1 recovery + low T2 → high T1/T2)
#   2. Project ribbon volume onto midthickness surface  — "myelin-style" sampling
#      walks a cylinder along the surface normal, weighted by thickness
#   3. Light surface-space smoothing (4mm FWHM)
#
# Inputs (from steps 01/03):
#   preproc/T1_restore.nii.gz, T2_restore.nii.gz   (bias-corrected, in T1 space)
#   anat/ribbon.nii.gz                              (3=L_GM, 42=R_GM)
#   anat/{L,R}.midthickness.surf.gii
#   anat/{L,R}.thickness.shape.gii
#   anat/{L,R}.cortex.shape.gii
#
# Outputs (under derivatives/myelin_map/<subject>/):
#   T1wDividedByT2w.nii.gz                  — volume T1/T2 (whole brain)
#   T1wDividedByT2w_ribbon.nii.gz           — same, masked to cortical GM only
#   {L,R}.MyelinMap.native.func.gii          — surface myelin map per hemi
#   {L,R}.SmoothedMyelinMap.native.func.gii  — same, lightly smoothed (FWHM 4mm)
#   MyelinMap.dscalar.nii                    — joined CIFTI for visualization
#   SmoothedMyelinMap.dscalar.nii

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
PREPROC="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc"
ANAT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/anat"
OUT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}"

# HCP defaults from CreateMyelinMaps.sh
LEFT_GM=3
RIGHT_GM=42
MYELIN_FWHM=5      # for volume-to-surface mapping cylinder
SMOOTH_FWHM=4      # for surface smoothing afterwards

echo "[04] subject=${SUBJECT}"
echo "     preproc = $PREPROC"
echo "     anat    = $ANAT"
echo "     out     = $OUT"

# 1. T1/T2 ratio (whole brain), bias-corrected inputs
echo "[04.1] T1wDividedByT2w = T1_restore / T2_restore"
fslmaths "$PREPROC/T1_restore.nii.gz" -div "$PREPROC/T2_restore.nii.gz" -abs "$OUT/T1wDividedByT2w.nii.gz" -odt float

# 2. Mask to cortical ribbon (left+right GM only)
echo "[04.2] T1wDividedByT2w_ribbon (cortical GM only)"
wb_command -volume-math \
    "(t1t2) * (((ribbon > ($LEFT_GM - 0.01)) * (ribbon < ($LEFT_GM + 0.01))) + ((ribbon > ($RIGHT_GM - 0.01)) * (ribbon < ($RIGHT_GM + 0.01))))" \
    "$OUT/T1wDividedByT2w_ribbon.nii.gz" \
    -var t1t2 "$OUT/T1wDividedByT2w.nii.gz" \
    -var ribbon "$ANAT/ribbon.nii.gz"

# Convert FWHM to sigma (FWHM = 2*sqrt(2*ln(2)) * sigma)
MYELIN_SIGMA=$(echo "$MYELIN_FWHM / (2 * sqrt(2 * l(2)))" | bc -l)
SMOOTH_SIGMA=$(echo "$SMOOTH_FWHM / (2 * sqrt(2 * l(2)))" | bc -l)
echo "     myelin sigma = $MYELIN_SIGMA mm  (FWHM=$MYELIN_FWHM)"
echo "     smooth sigma = $SMOOTH_SIGMA mm  (FWHM=$SMOOTH_FWHM)"

# 3. Per-hemisphere: volume-to-surface (myelin-style), then surface smoothing
for hemi_pair in L:$LEFT_GM R:$RIGHT_GM; do
    HEMI="${hemi_pair%:*}"
    GM_LABEL="${hemi_pair#*:}"

    echo "[04.3] $HEMI: volume->surface (myelin-style, sigma=$MYELIN_SIGMA mm)"

    # Build a single-hemi ribbon mask
    wb_command -volume-math \
        "(ribbon > ($GM_LABEL - 0.01)) * (ribbon < ($GM_LABEL + 0.01))" \
        "$OUT/_temp_ribbon_${HEMI}.nii.gz" \
        -var ribbon "$ANAT/ribbon.nii.gz"

    # The HCP "myelin-style" volume-to-surface: weighted cylinder sampling.
    # Vertices lookat into the ribbon along their surface normal, weighted by
    # a Gaussian whose sigma scales with thickness.
    wb_command -volume-to-surface-mapping \
        "$OUT/T1wDividedByT2w.nii.gz" \
        "$ANAT/${HEMI}.midthickness.surf.gii" \
        "$OUT/${HEMI}.MyelinMap.native.func.gii" \
        -myelin-style \
        "$OUT/_temp_ribbon_${HEMI}.nii.gz" \
        "$ANAT/${HEMI}.thickness.shape.gii" \
        "$MYELIN_SIGMA"

    rm -f "$OUT/_temp_ribbon_${HEMI}.nii.gz"

    echo "[04.4] $HEMI: surface smoothing (sigma=$SMOOTH_SIGMA mm), restricted to cortex"
    wb_command -metric-smoothing \
        "$ANAT/${HEMI}.midthickness.surf.gii" \
        "$OUT/${HEMI}.MyelinMap.native.func.gii" \
        "$SMOOTH_SIGMA" \
        "$OUT/${HEMI}.SmoothedMyelinMap.native.func.gii" \
        -roi "$ANAT/${HEMI}.cortex.shape.gii"
done

# 4. Combine into CIFTI dscalar (easy to view in wb_view, single file)
echo "[04.5] joining hemis into CIFTI dscalar"
wb_command -cifti-create-dense-scalar \
    "$OUT/MyelinMap.dscalar.nii" \
    -left-metric "$OUT/L.MyelinMap.native.func.gii" \
    -roi-left "$ANAT/L.cortex.shape.gii" \
    -right-metric "$OUT/R.MyelinMap.native.func.gii" \
    -roi-right "$ANAT/R.cortex.shape.gii"

wb_command -cifti-create-dense-scalar \
    "$OUT/SmoothedMyelinMap.dscalar.nii" \
    -left-metric "$OUT/L.SmoothedMyelinMap.native.func.gii" \
    -roi-left "$ANAT/L.cortex.shape.gii" \
    -right-metric "$OUT/R.SmoothedMyelinMap.native.func.gii" \
    -roi-right "$ANAT/R.cortex.shape.gii"

# 5. Apply HCP-style colormap (videen_style, 4-96 percentile auto-scale)
for f in MyelinMap SmoothedMyelinMap; do
    wb_command -cifti-palette \
        "$OUT/${f}.dscalar.nii" \
        MODE_AUTO_SCALE_PERCENTAGE \
        "$OUT/${f}.dscalar.nii" \
        -pos-percent 4 96 \
        -palette-name videen_style \
        -disp-pos true -disp-neg false -disp-zero false
done

echo "[04] done. Outputs:"
ls -la "$OUT"/*.{nii.gz,func.gii,dscalar.nii} 2>/dev/null
