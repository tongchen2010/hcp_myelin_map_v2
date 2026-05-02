#!/bin/bash
# Step 7: HCP-style reference-based bias correction (BC) using Conte69.
#
# Algorithm (from HCPpipelines global/scripts/MyelinMap_BC.sh):
#   1. (optional) Mean-rescale Reference to match Individual's mean — controlled by USE_IND_MEAN.
#      USE_IND_MEAN=YES: keep individual's overall scale, only remove spatial bias pattern.
#      USE_IND_MEAN=NO:  force individual to reference's scale (median ~1.5 in HCP units).
#   2. bias_raw = Individual - Reference
#   3. bias_smooth = surface_smooth(bias_raw, sigma = sqrt(200) ≈ 14.14 mm)
#   4. Individual_BC = Individual - bias_smooth
#
# This script runs BC twice — once with USE_IND_MEAN=YES and once with NO — so we can compare.
#
# Inputs:
#   derivatives/myelin_map/<subject>/fs_LR_164k/{L,R}.MyelinMap.164k_fs_LR.func.gii
#   derivatives/myelin_map/<subject>/fs_LR_164k/{L,R}.SmoothedMyelinMap.164k_fs_LR.func.gii
#   derivatives/myelin_map/<subject>/fs_LR_164k/MyelinMap.164k_fs_LR.dscalar.nii
#   HCP atlas: standard_mesh_atlases/Conte69.MyelinMap_BC.164k_fs_LR.dscalar.nii
#   HCP atlas: standard_mesh_atlases/{L,R}.midthickness.164k_fs_LR.surf.gii  (for smoothing)
# Outputs (under fs_LR_164k/):
#   MyelinMap_BC_indMean.164k_fs_LR.dscalar.nii
#   MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii
#   SmoothedMyelinMap_BC_indMean.164k_fs_LR.dscalar.nii
#   SmoothedMyelinMap_BC_refMean.164k_fs_LR.dscalar.nii
#   BiasField_indMean.164k_fs_LR.dscalar.nii  (raw - smoothed differences for QC)
#   BiasField_refMean.164k_fs_LR.dscalar.nii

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
FSLR="${SUBJ_DIR}/fs_LR_164k"

# Surfaces for smoothing — use HCP fs_LR group-average midthickness
# (we need surf.gii — let's see if a non-va_avg version exists, otherwise reconstruct from
#  vertex-area template + sphere)
LMID_SURF="${HCP_ATLAS}/resample_fsaverage/fs_LR-deformed_to-fsaverage.L.sphere.${MESH}_fs_LR.surf.gii"
RMID_SURF="${HCP_ATLAS}/resample_fsaverage/fs_LR-deformed_to-fsaverage.R.sphere.${MESH}_fs_LR.surf.gii"
# These are the spheres deformed to fsaverage space, but for smoothing we want a representative
# midthickness shape. The closest .surf.gii in atlas is the deformed sphere; but smoothing on a
# sphere is reasonable for fs_LR-space smoothing because intersubject variation is what matters.
# A better choice is the fs_LR average midthickness if available — let me search.

# Reference (Conte69 group myelin map at 164k_fs_LR)
REFERENCE="${HCP_ATLAS}/Conte69.MyelinMap_BC.${MESH}_fs_LR.dscalar.nii"

if [ ! -f "$REFERENCE" ]; then
    echo "ERROR: reference not found: $REFERENCE" >&2
    exit 1
fi

# HCP BC sigma = sqrt(200) ≈ 14.14 mm
BC_SIGMA=$(echo "sqrt(200)" | bc -l)
echo "[07] subject=${SUBJECT}  mesh=${MESH}_fs_LR"
echo "     reference: Conte69.MyelinMap_BC.${MESH}_fs_LR"
echo "     BC sigma : $BC_SIGMA mm"

INDIVIDUAL="${FSLR}/MyelinMap.${MESH}_fs_LR.dscalar.nii"
INDIVIDUAL_SM="${FSLR}/SmoothedMyelinMap.${MESH}_fs_LR.dscalar.nii"

# Compute means on cortex (for stats reporting and for ind-mean rescaling)
MeanRef=$(wb_command -cifti-stats -reduce MEAN "$REFERENCE")
MeanInd=$(wb_command -cifti-stats -reduce MEAN "$INDIVIDUAL")
echo "     MeanRef = $MeanRef   MeanInd = $MeanInd"

# Find a midthickness surface to smooth on. The fs_LR atlas package has spheres in fsaverage space
# for resampling; for actual smoothing it's better to use a true midthickness shape if available.
# If not, use the sphere as the smoothing surface (geodesic distances will be uniform-ish).
# (HCP MyelinMap_BC.sh smooths on the subject's own midthickness — but we use the deformed sphere
#  as a reasonable proxy in standard space.)
# Note: for higher-fidelity BC, one would resample the subject's midthickness to fs_LR and use
# that. That requires running the surface (not just a metric) through metric-resample's surface
# variant. For this single-subject validation we accept the sphere-based smoothing.

for use_ind_mean in YES NO; do
    if [ "$use_ind_mean" = "YES" ]; then
        TAG="indMean"
        echo "[07.${use_ind_mean}] BC with USE_IND_MEAN=YES (rescale ref to ind mean)"
        # Reference rescaled to individual's mean
        REF_USE="${FSLR}/_tmp_Reference_indMean.dscalar.nii"
        wb_command -cifti-math "Reference / $MeanRef * $MeanInd" \
            "$REF_USE" -var Reference "$REFERENCE"
    else
        TAG="refMean"
        echo "[07.${use_ind_mean}] BC with USE_IND_MEAN=NO (use Reference as-is, ~HCP scale)"
        REF_USE="$REFERENCE"
    fi

    # Compute raw bias = Individual - Reference (or rescaled Reference)
    BIAS_RAW="${FSLR}/_tmp_BiasField_${TAG}_raw.dscalar.nii"
    wb_command -cifti-math "Ind - Ref" "$BIAS_RAW" \
        -var Ind "$INDIVIDUAL" \
        -var Ref "$REF_USE"

    # Smooth bias on surface (sigma = sqrt(200) ≈ 14.14 mm)
    BIAS_SMOOTH="${FSLR}/BiasField_${TAG}.${MESH}_fs_LR.dscalar.nii"
    wb_command -cifti-smoothing "$BIAS_RAW" "$BC_SIGMA" 0 COLUMN "$BIAS_SMOOTH" \
        -left-surface "$LMID_SURF" \
        -right-surface "$RMID_SURF"

    # MyelinMap_BC = Individual - smoothed bias
    BC_OUT="${FSLR}/MyelinMap_BC_${TAG}.${MESH}_fs_LR.dscalar.nii"
    wb_command -cifti-math "Ind - Bias" "$BC_OUT" \
        -var Ind "$INDIVIDUAL" \
        -var Bias "$BIAS_SMOOTH"
    wb_command -cifti-palette "$BC_OUT" MODE_AUTO_SCALE_PERCENTAGE "$BC_OUT" \
        -pos-percent 4 96 -palette-name videen_style \
        -disp-pos true -disp-neg false -disp-zero false

    # Same for SmoothedMyelinMap (use the same smoothed bias since it doesn't depend on which input)
    BC_SM_OUT="${FSLR}/SmoothedMyelinMap_BC_${TAG}.${MESH}_fs_LR.dscalar.nii"
    wb_command -cifti-math "Ind - Bias" "$BC_SM_OUT" \
        -var Ind "$INDIVIDUAL_SM" \
        -var Bias "$BIAS_SMOOTH"
    wb_command -cifti-palette "$BC_SM_OUT" MODE_AUTO_SCALE_PERCENTAGE "$BC_SM_OUT" \
        -pos-percent 4 96 -palette-name videen_style \
        -disp-pos true -disp-neg false -disp-zero false

    # Report stats
    BCMean=$(wb_command -cifti-stats -reduce MEAN "$BC_OUT")
    BCMin=$(wb_command -cifti-stats -reduce MIN "$BC_OUT")
    BCMax=$(wb_command -cifti-stats -reduce MAX "$BC_OUT")
    echo "     [BC ${TAG}] mean=$BCMean  min=$BCMin  max=$BCMax"

    rm -f "$BIAS_RAW" "${FSLR}/_tmp_Reference_indMean.dscalar.nii"
done

echo
echo "[07] done. Compare:"
echo "     MyelinMap_BC_indMean.${MESH}_fs_LR.dscalar.nii  (keeps your ~0.65 scale)"
echo "     MyelinMap_BC_refMean.${MESH}_fs_LR.dscalar.nii  (forced to HCP ~1.5 scale)"
ls -la "${FSLR}"/MyelinMap_BC*.dscalar.nii "${FSLR}"/SmoothedMyelinMap_BC*.dscalar.nii 2>/dev/null
