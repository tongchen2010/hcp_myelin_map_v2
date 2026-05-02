#!/bin/bash
# Step 8: Resample BC'd myelin maps from fs_LR 164k back to native mesh.
#
# So we can put them as scalars on the native midthickness surface for VTK / wb_view.
# Reverse of step 06 — same spheres, swapped current/new.

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
HCP_ATLAS="/home/tong/HCPpipelines/global/templates/standard_mesh_atlases"
MESH="164k"
SUBJ_DIR="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}"
ANAT="${SUBJ_DIR}/anat"
FSLR="${SUBJ_DIR}/fs_LR_164k"

export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

echo "[08] subject=${SUBJECT}: resample BC maps fs_LR ${MESH} -> native"

for KIND in MyelinMap_BC_indMean MyelinMap_BC_refMean SmoothedMyelinMap_BC_indMean SmoothedMyelinMap_BC_refMean; do
    CIFTI_IN="${FSLR}/${KIND}.${MESH}_fs_LR.dscalar.nii"
    if [ ! -f "$CIFTI_IN" ]; then
        echo "WARN: $CIFTI_IN missing, skipping"
        continue
    fi

    # Split CIFTI into per-hemi GIFTI metrics (atlas-roi length)
    L_TMP="${FSLR}/_tmp_L_${KIND}.func.gii"
    R_TMP="${FSLR}/_tmp_R_${KIND}.func.gii"
    wb_command -cifti-separate "$CIFTI_IN" COLUMN \
        -metric CORTEX_LEFT "$L_TMP" \
        -metric CORTEX_RIGHT "$R_TMP"

    for hemi_pair in lh:L rh:R; do
        HEMI_FS="${hemi_pair%:*}"
        HEMI="${hemi_pair#*:}"

        SUBJ_SPHERE="${FSLR}/${HEMI}.sphere.reg.surf.gii"
        FSLR_SPHERE="${HCP_ATLAS}/resample_fsaverage/fs_LR-deformed_to-fsaverage.${HEMI}.sphere.${MESH}_fs_LR.surf.gii"
        SUBJ_VA="${FSLR}/${HEMI}.midthickness_va.native.shape.gii"
        FSLR_VA="${HCP_ATLAS}/resample_fsaverage/fs_LR.${HEMI}.midthickness_va_avg.${MESH}_fs_LR.shape.gii"
        FSLR_ATLASROI="${HCP_ATLAS}/${HEMI}.atlasroi.${MESH}_fs_LR.shape.gii"

        IN_HEMI="${FSLR}/_tmp_${HEMI}_${KIND}.func.gii"
        OUT_HEMI="${SUBJ_DIR}/${HEMI}.${KIND}.native.func.gii"

        # Resample fs_LR -> native (reverse direction of step 06)
        wb_command -metric-resample \
            "$IN_HEMI" \
            "$FSLR_SPHERE" \
            "$SUBJ_SPHERE" \
            ADAP_BARY_AREA \
            "$OUT_HEMI" \
            -area-metrics "$FSLR_VA" "$SUBJ_VA" \
            -current-roi "$FSLR_ATLASROI"

        echo "  ${HEMI} ${KIND} -> $OUT_HEMI"
    done
    rm -f "$L_TMP" "$R_TMP"
done

echo "[08] done."
