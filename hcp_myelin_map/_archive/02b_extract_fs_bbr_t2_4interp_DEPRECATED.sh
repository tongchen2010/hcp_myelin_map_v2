#!/bin/bash
# Step 2b: Extract FreeSurfer's internal T2-to-T1 BBR registration
#          and use it as the final T2 alignment for myelin mapping.
#
# WHY THIS STEP EXISTS
# --------------------
# Step 01 used FSL flirt with mutual information (MI) to do an initial T2→T1
# rigid alignment. That alignment was passed to recon-all -T2pial, which
# internally runs `bbregister` on the T2 to refine the alignment using FS's
# white-matter SURFACE (sub-voxel precision, more accurate than voxel-level
# WM segmentation as in FSL's flirt-bbr).
#
# This step takes the T2 FS bbregister has already produced (mri/T2.prenorm.mgz —
# T2 BBR-aligned to T1 conformed space, BEFORE FS's intensity normalization)
# and reslices it onto our T1 working grid, replacing step 01's MI-aligned T2.
#
# This is equivalent to HCP CreateMyelinMaps.sh's "post-FS T2 transform refinement"
# (https://github.com/Washington-University/HCPpipelines, line 144 of CreateMyelinMaps.sh).
#
# WHY NOT USE FSL flirt-bbr DIRECTLY
# ----------------------------------
# We tried (see _archive/01c_hcp_fsl_bbr_FAILED.sh and the registration QC report).
# FSL flirt-bbr ran 4 hours on AMD Zen4 and converged to a wrong rotation, leaving
# 4,470 ribbon voxels landing on near-zero T2 (vs 1 voxel for FS-internal BBR).
# The literal HCP method failed; the FS-equivalent method works fine.
#
# WHY USE T2.prenorm.mgz AND NOT T2.mgz
# -------------------------------------
# T2.mgz has FS-internal intensity normalization applied (mean halved). The myelin
# map needs raw-like T2 intensities so that the T1/T2 ratio reflects the true tissue
# contrast. T2.prenorm.mgz is BBR-aligned but NOT intensity-normalized — exactly
# what we need.
#
# IMPORTANT: this overwrites step 01's outputs. Backup is saved to _backup_MI/.
#
# INPUTS
# ------
#   derivatives/myelin_map/<subject>/preproc/T1.nii.gz       (T1 working ref grid)
#   derivatives/freesurfer/<subject>/mri/T2.prenorm.mgz      (FS BBR-aligned T2,
#                                                             pre-intensity-normalization)
#
# OUTPUTS (overwrite step 01 outputs in preproc/)
# -------
#   T2_to_T1.nii.gz       T2 BBR-aligned to T1 grid (replaces MI version)
#   T2_to_T1.mat          FSL-format matrix from FS T2raw.lta (reference only)
#   bias_field.nii.gz     sqrt(T1·T2) re-computed
#   T1_restore.nii.gz     T1 / bias_field (re-computed)
#   T2_restore.nii.gz     T2 / bias_field (re-computed)
#
# Backup of step 01 MI outputs is saved to preproc/_backup_MI/.

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="/media/tong/hdd_2/data/myelin_map"
OUT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc"
FS_SUBJ="${PROJECT_ROOT}/derivatives/freesurfer/${SUBJECT}"

if [ ! -f "$FS_SUBJ/mri/T2.prenorm.mgz" ]; then
    echo "ERROR: $FS_SUBJ/mri/T2.prenorm.mgz not found." >&2
    echo "Did recon-all run with -T2pial? See step 02_recon_all.sh." >&2
    exit 1
fi

if [ ! -f "$OUT/T1.nii.gz" ]; then
    echo "ERROR: $OUT/T1.nii.gz not found. Run step 01_register_t2_to_t1.sh first." >&2
    exit 1
fi

export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

T1="$OUT/T1.nii.gz"

# Backup step 01 MI outputs (idempotent: only backs up if not already backed up)
mkdir -p "$OUT/_backup_MI"
for f in T2_to_T1.nii.gz T2_to_T1.mat bias_field.nii.gz T1_restore.nii.gz T2_restore.nii.gz; do
    if [ -f "$OUT/$f" ] && [ ! -f "$OUT/_backup_MI/$f" ]; then
        cp "$OUT/$f" "$OUT/_backup_MI/$f"
    fi
done

echo "[02b] subject=${SUBJECT}: extract FS-internal BBR T2 alignment"
echo "      T1 ref     = $T1"
echo "      FS T2.prenorm.mgz = $FS_SUBJ/mri/T2.prenorm.mgz"

# 1. Reslice FS's T2.prenorm.mgz to T1.nii.gz grid.
#    T2.prenorm.mgz is in FS conformed space (1mm cubic 256³, BBR-aligned to T1).
#    We just need to bring it onto our T1.nii.gz grid (which differs by orientation).
#    Cubic interp + -odt float prevents int16 overflow on negative values.
echo "[02b.1] reslice T2.prenorm.mgz → T1 grid"
mri_convert --resample_type cubic -odt float \
    --reslice_like "$T1" \
    "$FS_SUBJ/mri/T2.prenorm.mgz" "$OUT/T2_to_T1.nii.gz"

# 2. Save FS LTA also as FSL .mat for reference (not actually applied).
echo "[02b.2] convert FS T2raw.lta → FSL .mat (reference only)"
T1_CONFORMED="$FS_SUBJ/mri/orig/001.mgz"
T2_RAW_FS="$FS_SUBJ/mri/orig/T2raw.mgz"
if [ -f "$FS_SUBJ/mri/transforms/T2raw.lta" ] && [ -f "$T2_RAW_FS" ] && [ -f "$T1_CONFORMED" ]; then
    lta_convert \
        --inlta "$FS_SUBJ/mri/transforms/T2raw.lta" \
        --outfsl "$OUT/T2_to_T1.mat" \
        --src "$T2_RAW_FS" \
        --trg "$T1_CONFORMED" 2>&1 | tail -2
fi

# 3. Recompute bias field = sqrt(T1·T2), smoothed (FWHM 4mm) and normalized to mean=1.
echo "[02b.3] recompute bias_field = sqrt(T1·T2_in_T1)"
fslmaths "$T1" -mul "$OUT/T2_to_T1.nii.gz" -sqrt -abs "$OUT/_bias_raw.nii.gz" -odt float
fslmaths "$OUT/_bias_raw.nii.gz" -s 4 "$OUT/_bias_sm.nii.gz"
MEAN=$(fslstats "$OUT/_bias_sm.nii.gz" -k "$OUT/_bias_sm.nii.gz" -M | awk '{print $1}')
echo "      mean(bias_field, smoothed nonzero) = $MEAN"
fslmaths "$OUT/_bias_sm.nii.gz" -div $MEAN "$OUT/bias_field.nii.gz"
rm -f "$OUT/_bias_raw.nii.gz" "$OUT/_bias_sm.nii.gz"

# 4. Recompute T1_restore + T2_restore (each divided by bias_field).
echo "[02b.4] T1_restore = T1 / bias  ;  T2_restore = T2_in_T1 / bias"
fslmaths "$T1"                   -div "$OUT/bias_field.nii.gz" "$OUT/T1_restore.nii.gz"
fslmaths "$OUT/T2_to_T1.nii.gz"  -div "$OUT/bias_field.nii.gz" "$OUT/T2_restore.nii.gz"

echo "[02b] done. preproc/ now uses FS-internal BBR T2 alignment."
ls -la "$OUT" | grep -v "^d" | grep -v "^total"
