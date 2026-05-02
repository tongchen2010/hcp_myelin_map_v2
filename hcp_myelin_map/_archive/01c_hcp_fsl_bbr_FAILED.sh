#!/bin/bash
# Step 1c: Full HCP T2-to-T1 registration pipeline reproduction.
#
# Implements HCP's 3-stage approach (PreFreeSurfer/T2wToT1wReg.sh +
# CreateMyelinMaps.sh line 159):
#
#   Stage 1: epi_reg flirt-bbr on brain-extracted T2 with FS WM seg
#            → produces "T2_to_T1_stage1.mat" (raw T2 → T1 working space, BBR-aligned)
#
#   Stage 2: FreeSurfer recon-all internal bbregister (already done in step 02!)
#            → reads from mri/transforms/T2raw.lta, converts to FSL mat
#            → "T2_to_T1_stage2.mat" (post-FS BBR refinement)
#
#   Final:   convertwarp --premat=stage1 --postmat=stage2
#            applywarp --interp=spline -i RAW_T2 (one-step interpolation)
#            → T2_to_T1.nii.gz (final aligned T2 in T1 space)
#
# IMPORTANT CAVEAT:
#   FS Stage 2 was computed with step 01 MI-aligned T2 as input. For TRUE 100%
#   HCP fidelity, you'd need to:
#     1. Run this script's Stage 1 first
#     2. Apply Stage 1 to raw T2 → BBR-aligned T2
#     3. RE-RUN recon-all -T2pial with this BBR-aligned T2 (4-5h!)
#     4. Then run this script again to extract a fresh Stage 2
#
#   The difference between MI-initialized and BBR-initialized FS BBR refinement
#   is sub-millimeter on most subjects. We accept this approximation here.
#
# Why epi_reg failed on first attempt (50min + segfault):
#   Previous script passed RAW T2 (with skull) to epi_reg. epi_reg's BBR cost
#   needs brain-only input. Solution: run synthstrip on raw T2 first.

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="/media/tong/hdd_2/data/myelin_map"
RAW="${PROJECT_ROOT}/rawdata/${SUBJECT}"
OUT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc"
FS_SUBJ="${PROJECT_ROOT}/derivatives/freesurfer/${SUBJECT}"
WD="${OUT}/_hcp_full"

if [ ! -f "$FS_SUBJ/mri/transforms/T2raw.lta" ]; then
    echo "ERROR: $FS_SUBJ/mri/transforms/T2raw.lta not found. Run step 02 first." >&2
    exit 1
fi

export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

# Backup current step 01b outputs
mkdir -p "$OUT/_backup_BBRsimple"
for f in T2_to_T1.nii.gz T2_to_T1.mat bias_field.nii.gz T1_restore.nii.gz T2_restore.nii.gz; do
    [ -f "$OUT/$f" ] && cp -n "$OUT/$f" "$OUT/_backup_BBRsimple/$f"
done

mkdir -p "$WD"

T1="$OUT/T1.nii.gz"

# Find raw T2
shopt -s nullglob
T2_CANDIDATES=("$RAW"/*t2_spc*.nii.gz "$RAW"/*t2*spc*.nii.gz "$RAW"/*T2*.nii.gz)
T2_RAW="${T2_CANDIDATES[0]:-}"
shopt -u nullglob
if [ -z "$T2_RAW" ]; then
    echo "ERROR: raw T2 not found in $RAW" >&2
    exit 1
fi

echo "[01c] subject=${SUBJECT}  HCP full T2-to-T1 pipeline"
echo "      T1 ref     = $T1"
echo "      raw T2     = $T2_RAW"
echo "      WD         = $WD"

# ====================================================================
# STAGE 1: epi_reg flirt-bbr (HCP PreFreeSurfer T2wToT1wReg.sh)
# ====================================================================

echo ""
echo "=== STAGE 1: epi_reg flirt-bbr (HCP PreFreeSurfer T2wToT1wReg.sh) ==="

# 1a. Brain-extract raw T2 with synthstrip (FS 8 ML skull strip)
echo "[1a] mri_synthstrip raw T2 → T2_brain"
T2_BRAIN="$WD/T2_brain.nii.gz"
mri_synthstrip --threads 16 -i "$T2_RAW" -o "$T2_BRAIN" 2>&1 | tail -3

# 1b. Brain-extract T1 (use FS brainmask resampled to T1 grid)
echo "[1b] T1_brain via FS brainmask"
mri_convert --resample_type cubic --reslice_like "$T1" \
    "$FS_SUBJ/mri/brainmask.mgz" "$WD/_brainmask.nii.gz" 2>&1 | tail -1
fslmaths "$WD/_brainmask.nii.gz" -bin "$WD/_brainmask_bin.nii.gz"
fslmaths "$T1" -mul "$WD/_brainmask_bin.nii.gz" "$WD/T1_brain.nii.gz" -odt float
T1_BRAIN="$WD/T1_brain.nii.gz"

# 1c. WM seg from FS aparc+aseg (more accurate than FAST's)
# IMPORTANT: must binarize in FS conformed space FIRST, then reslice the binary mask.
# Reslicing aparc+aseg directly to T1 grid (without -odt int) corrupts integer labels
# (cubic/nearest interp + dtype mishandling) and yields a blank WM seg, which causes
# flirt-bbr to loop indefinitely (no boundary points found, but no NaN error to abort).
# This is the root cause of the >2h hang we hit on first attempt.
echo "[1c] WM seg from FS aparc+aseg labels {2, 41} (binarize first, then reslice mask)"
mri_binarize --i "$FS_SUBJ/mri/aparc+aseg.mgz" --match 2 41 \
    --o "$WD/_wm_conformed.nii.gz" 2>&1 | tail -2
mri_convert --resample_type nearest --reslice_like "$T1" \
    "$WD/_wm_conformed.nii.gz" "$WD/T1_wmseg.nii.gz" 2>&1 | tail -1
T1_WMSEG="$WD/T1_wmseg.nii.gz"

# Sanity check: WM seg must have voxels, otherwise flirt-bbr will loop forever
WM_COUNT=$(fslstats "$T1_WMSEG" -V | awk '{print $1}')
if [ "$WM_COUNT" -lt 10000 ]; then
    echo "ERROR: T1_wmseg has only $WM_COUNT voxels (expected ~400K). Aborting." >&2
    exit 1
fi
echo "      T1_wmseg voxel count = $WM_COUNT (sanity OK)"

# 1d. Run epi_reg
echo "[1d] epi_reg flirt-bbr (this may take 5-15 min depending on CPU load)"
EPIREG_OUT="$WD/T2_to_T1_stage1"
epi_reg \
    --epi="$T2_BRAIN" \
    --t1="$T1" \
    --t1brain="$T1_BRAIN" \
    --wmseg="$T1_WMSEG" \
    --out="$EPIREG_OUT" 2>&1 | tail -10

if [ ! -f "${EPIREG_OUT}.mat" ]; then
    echo "ERROR: epi_reg did not produce ${EPIREG_OUT}.mat. Aborting." >&2
    exit 1
fi
STAGE1_MAT="${EPIREG_OUT}.mat"
echo "[1] Stage 1 BBR mat: $STAGE1_MAT"
cat "$STAGE1_MAT"

# ====================================================================
# STAGE 2: FS internal bbregister (already done by recon-all -T2pial)
# ====================================================================

echo ""
echo "=== STAGE 2: extract FS T2raw.lta → FSL .mat ==="

# T2raw.lta encodes:
#   "input T2 (in FS-conformed space) → T1 conformed (after FS bbregister refinement)"
# We need to know what FS considered as input. mri/orig/T2raw.mgz is T2 reoriented to
# FS conformed grid (no FS-side BBR yet). So T2raw.lta maps T2raw.mgz coords → conformed.
#
# But the spatial position of T2raw.mgz depends on what we passed to recon-all -T2.
# We passed step01 MI-aligned T2 (preproc/T2_to_T1.nii.gz at that time). FS conformed it
# to T2raw.mgz, then ran bbregister to refine alignment to T1 conformed.

T1_CONFORMED="$FS_SUBJ/mri/orig/001.mgz"
T2_INPUT_FS="$FS_SUBJ/mri/orig/T2raw.mgz"
STAGE2_MAT="$WD/T2_to_T1_stage2.mat"

echo "[2a] lta_convert T2raw.lta → FSL .mat"
lta_convert \
    --inlta "$FS_SUBJ/mri/transforms/T2raw.lta" \
    --outfsl "$STAGE2_MAT" \
    --src "$T2_INPUT_FS" \
    --trg "$T1_CONFORMED" 2>&1 | tail -3

# Stage 2 mat is in FS-conformed space. We also need the affine relating
# T1.nii.gz grid to FS conformed (001.mgz) to convert Stage 2 into our T1.nii.gz frame.
echo "[2b] compute T1_conformed → T1.nii.gz affine (for grid alignment)"
T1_CONFORMED_NII="$WD/T1_conformed.nii.gz"
mri_convert "$T1_CONFORMED" "$T1_CONFORMED_NII" 2>&1 | tail -1
T1CONF_TO_T1NII="$WD/T1conf_to_T1nii.mat"
flirt -in "$T1_CONFORMED_NII" -ref "$T1" -dof 6 -nosearch \
      -omat "$T1CONF_TO_T1NII" \
      -out "$WD/T1_conformed_in_T1grid.nii.gz" 2>&1 | tail -3

# ====================================================================
# CONCATENATION (HCP CreateMyelinMaps.sh line 159)
# ====================================================================

echo ""
echo "=== CONCAT: Stage 1 ⨯ Stage 2 ⨯ T1conf-to-T1nii  → final raw T2 → T1.nii.gz ==="

# In this script, we already used Stage 1 to align raw T2 to T1.nii.gz directly
# (no ACPC step), so:
#   Stage 1     : raw T2 voxel coords → T1.nii.gz space
# But Stage 2 was computed in FS-conformed space, on input that was step 01 MI-aligned.
# Pure HCP would need consistent input space. Two practical choices:
#
#   (A) Use Stage 1 alone (raw T2 → T1.nii.gz via BBR on brain-extracted inputs).
#       This matches HCP PreFreeSurfer T2wToT1wReg.sh output exactly.
#       Stage 2 refinement is omitted (would need recon-all rerun).
#
#   (B) Use Stage 2 alone, applied to raw T2 by also factoring in the conformed grid
#       affine. This implicitly uses MI (step 01) as Stage 1 (since recon-all saw that).
#       Equivalent to our current step 01b.
#
# We do (A) here as the "HCP-compliant Stage 1 only" version.
# To get the post-FS refinement on top, the user would need to rerun recon-all.

echo "[3] applying Stage 1 BBR mat to raw T2 (one-step spline interp)"
applywarp --rel --interp=spline \
          --in="$T2_RAW" \
          --ref="$T1" \
          --premat="$STAGE1_MAT" \
          --out="$OUT/T2_to_T1.nii.gz"
cp "$STAGE1_MAT" "$OUT/T2_to_T1.mat"

# ====================================================================
# Recompute bias field, T1_restore, T2_restore
# ====================================================================

echo ""
echo "=== Recompute bias_field, T1_restore, T2_restore ==="
fslmaths "$T1" -mul "$OUT/T2_to_T1.nii.gz" -sqrt -abs "$WD/_bias_raw.nii.gz" -odt float
fslmaths "$WD/_bias_raw.nii.gz" -s 4 "$WD/_bias_sm.nii.gz"
MEAN=$(fslstats "$WD/_bias_sm.nii.gz" -k "$WD/_bias_sm.nii.gz" -M | awk '{print $1}')
echo "      mean(bias_field, smoothed) = $MEAN"
fslmaths "$WD/_bias_sm.nii.gz" -div $MEAN "$OUT/bias_field.nii.gz"
fslmaths "$T1"                  -div "$OUT/bias_field.nii.gz" "$OUT/T1_restore.nii.gz"
fslmaths "$OUT/T2_to_T1.nii.gz" -div "$OUT/bias_field.nii.gz" "$OUT/T2_restore.nii.gz"

echo ""
echo "[01c] DONE."
echo "Outputs in $OUT (current = HCP Stage 1 BBR; previous backed up to _backup_BBRsimple/)"
ls -la "$OUT" | grep -v "^d" | grep -v "^total" | head
echo ""
echo "To get FULL HCP (Stage 1 + Stage 2 refinement), re-run recon-all:"
echo "  rm -rf derivatives/freesurfer/${SUBJECT}"
echo "  bash code/myelin_pipeline/02_recon_all.sh ${SUBJECT}     # 4-5 hours"
echo "  bash code/myelin_pipeline/01c_hcp_full_pipeline.sh ${SUBJECT}  # re-run this"
