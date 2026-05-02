#!/bin/bash
# Step 6: Resample native-mesh myelin map to fs_LR 164k space.
#
# Bridge: subject native sphere -> fsaverage (via FS sphere.reg)
#         fs_LR 164k mesh -> fsaverage (via HCP fs_LR-deformed_to-fsaverage template)
# Both end up in fsaverage space so we can resample between them with wb_command.
#
# Inputs:
#   derivatives/freesurfer/<subject>/surf/{lh,rh}.sphere.reg     (FS, registered to fsaverage)
#   derivatives/myelin_map/<subject>/{L,R}.MyelinMap.native.func.gii
#   derivatives/myelin_map/<subject>/anat/{L,R}.midthickness.surf.gii
#   HCPpipelines templates: fs_LR-deformed_to-fsaverage.{L,R}.sphere.164k_fs_LR.surf.gii
#                           fs_LR.{L,R}.midthickness_va_avg.164k_fs_LR.shape.gii
# Outputs (under derivatives/myelin_map/<subject>/fs_LR_164k/):
#   {L,R}.sphere.reg.surf.gii            — FS sphere.reg in GIFTI
#   {L,R}.MyelinMap.164k_fs_LR.func.gii
#   {L,R}.SmoothedMyelinMap.164k_fs_LR.func.gii  (using OC-corrected if available)
#   {L,R}.cortex.164k_fs_LR.shape.gii    — 32k_fs_LR cortex ROI (no medial wall)
#   MyelinMap.164k_fs_LR.dscalar.nii
#   SmoothedMyelinMap.164k_fs_LR.dscalar.nii

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
HCP_ATLAS="/home/tong/HCPpipelines/global/templates/standard_mesh_atlases"

FS_SUBJ_DIR="${PROJECT_ROOT}/derivatives/freesurfer/${SUBJECT}"
SUBJ_DIR="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}"
ANAT="${SUBJ_DIR}/anat"
OUT="${SUBJ_DIR}/fs_LR_164k"
MESH="164k"

mkdir -p "$OUT"

export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

echo "[06] subject=${SUBJECT}, target mesh = ${MESH}_fs_LR"

# 1. Convert FS sphere.reg to GIFTI (FS sphere.reg is in fsaverage common space).
#    Since native FS surfaces are in tkregister space, we use --to-scanner to be consistent
#    — but actually for sphere we don't need scanner alignment, so skip --to-scanner here.
for hemi_pair in lh:L rh:R; do
    HEMI_FS="${hemi_pair%:*}"
    HEMI="${hemi_pair#*:}"

    SPHERE_GII="${OUT}/${HEMI}.sphere.reg.surf.gii"
    if [ ! -f "$SPHERE_GII" ]; then
        echo "[06.1] $HEMI: sphere.reg -> GIFTI"
        mris_convert "${FS_SUBJ_DIR}/surf/${HEMI_FS}.sphere.reg" "$SPHERE_GII"
    fi
done

# 1b. Compute subject native vertex-area metrics (needed for ADAP_BARY_AREA -area-metrics)
for hemi_pair in lh:L rh:R; do
    HEMI="${hemi_pair#*:}"
    SUBJ_VA="${OUT}/${HEMI}.midthickness_va.native.shape.gii"
    if [ ! -f "$SUBJ_VA" ]; then
        echo "[06.1b] $HEMI: compute native midthickness vertex areas"
        wb_command -surface-vertex-areas \
            "${ANAT}/${HEMI}.midthickness.surf.gii" \
            "$SUBJ_VA"
    fi
done

# 2. Resample MyelinMap and SmoothedMyelinMap from native to fs_LR 164k.
#    Use ADAP_BARY_AREA (HCP standard) — adaptive barycentric, area-corrected.
#    -area-metrics = pre-computed vertex area metrics (for both source and target)
for hemi_pair in lh:L rh:R; do
    HEMI_FS="${hemi_pair%:*}"
    HEMI="${hemi_pair#*:}"

    SUBJ_SPHERE="${OUT}/${HEMI}.sphere.reg.surf.gii"
    FSLR_SPHERE="${HCP_ATLAS}/resample_fsaverage/fs_LR-deformed_to-fsaverage.${HEMI}.sphere.${MESH}_fs_LR.surf.gii"
    SUBJ_VA="${OUT}/${HEMI}.midthickness_va.native.shape.gii"
    FSLR_VA="${HCP_ATLAS}/resample_fsaverage/fs_LR.${HEMI}.midthickness_va_avg.${MESH}_fs_LR.shape.gii"

    # Resample MyelinMap
    echo "[06.2] $HEMI: resample MyelinMap.native -> ${MESH}_fs_LR"
    wb_command -metric-resample \
        "${SUBJ_DIR}/${HEMI}.MyelinMap.native.func.gii" \
        "$SUBJ_SPHERE" \
        "$FSLR_SPHERE" \
        ADAP_BARY_AREA \
        "${OUT}/${HEMI}.MyelinMap.${MESH}_fs_LR.func.gii" \
        -area-metrics "$SUBJ_VA" "$FSLR_VA"

    # Resample SmoothedMyelinMap (use OC-corrected if available, else baseline)
    SMOOTH_NATIVE="${SUBJ_DIR}/${HEMI}.SmoothedMyelinMap_OC.native.func.gii"
    if [ ! -f "$SMOOTH_NATIVE" ]; then
        SMOOTH_NATIVE="${SUBJ_DIR}/${HEMI}.SmoothedMyelinMap.native.func.gii"
    fi
    echo "[06.3] $HEMI: resample SmoothedMyelinMap.native -> ${MESH}_fs_LR"
    wb_command -metric-resample \
        "$SMOOTH_NATIVE" \
        "$SUBJ_SPHERE" \
        "$FSLR_SPHERE" \
        ADAP_BARY_AREA \
        "${OUT}/${HEMI}.SmoothedMyelinMap.${MESH}_fs_LR.func.gii" \
        -area-metrics "$SUBJ_VA" "$FSLR_VA"

    # Resample cortex mask (so we know which fs_LR vertices have data)
    echo "[06.4] $HEMI: resample cortex mask -> ${MESH}_fs_LR"
    wb_command -metric-resample \
        "${ANAT}/${HEMI}.cortex.shape.gii" \
        "$SUBJ_SPHERE" \
        "$FSLR_SPHERE" \
        ADAP_BARY_AREA \
        "${OUT}/${HEMI}.cortex.${MESH}_fs_LR.shape.gii" \
        -area-metrics "$SUBJ_VA" "$FSLR_VA"
done

# 3. Build CIFTI dscalars from the resampled hemi metrics
#    Use HCP standard atlasroi (medial wall mask) so CIFTI vertex count matches Conte69 reference.
LATLAS_ROI="${HCP_ATLAS}/L.atlasroi.${MESH}_fs_LR.shape.gii"
RATLAS_ROI="${HCP_ATLAS}/R.atlasroi.${MESH}_fs_LR.shape.gii"

echo "[06.5] joining hemis into CIFTI dscalar (with HCP atlasroi medial-wall masking)"
for KIND in MyelinMap SmoothedMyelinMap; do
    wb_command -cifti-create-dense-scalar \
        "${OUT}/${KIND}.${MESH}_fs_LR.dscalar.nii" \
        -left-metric "${OUT}/L.${KIND}.${MESH}_fs_LR.func.gii" \
        -roi-left "$LATLAS_ROI" \
        -right-metric "${OUT}/R.${KIND}.${MESH}_fs_LR.func.gii" \
        -roi-right "$RATLAS_ROI"

    wb_command -cifti-palette \
        "${OUT}/${KIND}.${MESH}_fs_LR.dscalar.nii" \
        MODE_AUTO_SCALE_PERCENTAGE \
        "${OUT}/${KIND}.${MESH}_fs_LR.dscalar.nii" \
        -pos-percent 4 96 \
        -palette-name videen_style \
        -disp-pos true -disp-neg false -disp-zero false
done

echo "[06] done. Outputs in $OUT:"
ls -la "$OUT"
