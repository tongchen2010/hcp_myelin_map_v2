#!/bin/bash
# Step 2b: extract FS bbregister T2 alignment, HCP one-step interpolation.
#
# Concatenates all 4 transforms (step 01 MI + recon-all conform + FS bbregister
# refinement + back to T1.nii.gz grid) into ONE FSL matrix, then applies it to
# the raw T2 with a SINGLE spline interpolation. Matches HCP CreateMyelinMaps.sh's
# convertwarp+applywarp approach (line 159) and PreFreeSurfer's policy of
# accumulating xforms and resampling raw input only once.
#
# Math:
#   A = step 01 MI mat        (raw T2 → T1.nii.gz)            preproc/_backup_MI/T2_to_T1.mat
#   B = T1.nii.gz → conformed (orientation-only, ~identity)   computed via flirt -nosearch
#   C = T2raw.lta refinement  (T2raw.mgz → 001.mgz)           lta_convert from FS
#   D = conformed → T1.nii.gz (= B^-1)                        convert_xfm -inverse
#
#   For each T1.nii.gz target voxel x_T1, sample raw T2 at:
#     x_raw = A · D · C · B · x_T1
#
#   FSL convert_xfm convention: -concat M_LATER M_EARLIER yields M_LATER ∘ M_EARLIER.
#
# IMPORTANT: this overwrites step 01's outputs. Backup of step 01 (MI alignment)
# is saved to preproc/_backup_MI/.
#
# A previous 4-sequential-interp version of this step is archived at
# _archive/02b_extract_fs_bbr_t2_4interp_DEPRECATED.sh — kept for reference;
# do not use (extra ~0.4 mm blur, worse dynamic range).

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
RAW="${PROJECT_ROOT}/rawdata/${SUBJECT}"
OUT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc"
FS_SUBJ="${PROJECT_ROOT}/derivatives/freesurfer/${SUBJECT}"
WD="${OUT}/_onestep"

if [ ! -f "$FS_SUBJ/mri/transforms/T2raw.lta" ]; then
    echo "ERROR: $FS_SUBJ/mri/transforms/T2raw.lta not found. Run step 02 first." >&2
    exit 1
fi

export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

# Backup step 01 MI outputs to _backup_MI/ (idempotent). Step 01 leaves the MI
# matrix at preproc/T2_to_T1.mat; we need a stable copy because this script
# overwrites preproc/T2_to_T1.* with the BBR one-step result.
mkdir -p "$OUT/_backup_MI"
for f in T2_to_T1.nii.gz T2_to_T1.mat bias_field.nii.gz T1_restore.nii.gz T2_restore.nii.gz; do
    if [ -f "$OUT/$f" ] && [ ! -f "$OUT/_backup_MI/$f" ]; then
        cp "$OUT/$f" "$OUT/_backup_MI/$f"
    fi
done

if [ ! -f "$OUT/_backup_MI/T2_to_T1.mat" ]; then
    echo "ERROR: could not locate step 01 MI matrix (preproc/T2_to_T1.mat)." >&2
    echo "Run step 01 (01_register_t2_to_t1.sh) first." >&2
    exit 1
fi

mkdir -p "$WD"

# Find raw T2
shopt -s nullglob
T2_CANDIDATES=("$RAW"/*t2_spc*.nii.gz "$RAW"/*t2*spc*.nii.gz "$RAW"/*T2*.nii.gz)
RAW_T2="${T2_CANDIDATES[0]:-}"
shopt -u nullglob
if [ -z "$RAW_T2" ]; then
    echo "ERROR: raw T2 not found in $RAW" >&2
    exit 1
fi

T1="$OUT/T1.nii.gz"

echo "[02b-onestep] subject=${SUBJECT}: HCP one-step interpolation"
echo "      T1 ref     = $T1"
echo "      raw T2     = $RAW_T2"
echo "      WD         = $WD"

# A = step 01 MI mat
A_MAT="$OUT/_backup_MI/T2_to_T1.mat"

# B = T1.nii.gz → 001.mgz (FS conformed, header-only orientation alignment)
echo "[02b-os.1] B = T1.nii.gz → FS conformed (orientation)"
T1_CONF_NII="$WD/_001.nii.gz"
mri_convert "$FS_SUBJ/mri/orig/001.mgz" "$T1_CONF_NII" 2>&1 | tail -1
B_MAT="$WD/B_T1_to_conf.mat"
flirt -in "$T1" -ref "$T1_CONF_NII" -dof 6 -nosearch \
      -omat "$B_MAT" -out "$WD/_T1_in_conf.nii.gz" 2>&1 | tail -2

# D = inverse of B
echo "[02b-os.2] D = conformed → T1.nii.gz (inverse of B)"
D_MAT="$WD/D_conf_to_T1.mat"
convert_xfm -omat "$D_MAT" -inverse "$B_MAT"

# C = T2raw.lta refinement → FSL .mat (T2raw.mgz → 001.mgz)
echo "[02b-os.3] C = T2raw.lta → FSL .mat (FS bbregister refinement)"
C_MAT="$WD/C_T2raw_to_001.mat"
lta_convert \
    --inlta "$FS_SUBJ/mri/transforms/T2raw.lta" \
    --outfsl "$C_MAT" \
    --src "$FS_SUBJ/mri/orig/T2raw.mgz" \
    --trg "$FS_SUBJ/mri/orig/001.mgz" 2>&1 | tail -2

# Concatenate: M_combined = A · D · C · B  (applied right-to-left to T1.nii.gz target voxel)
echo "[02b-os.4] concat M_combined = A · D · C · B"
convert_xfm -omat "$WD/CB.mat"   -concat "$C_MAT" "$B_MAT"
convert_xfm -omat "$WD/DCB.mat"  -concat "$D_MAT" "$WD/CB.mat"
convert_xfm -omat "$WD/ADCB.mat" -concat "$A_MAT" "$WD/DCB.mat"

# Apply combined transform with ONE spline interp
echo "[02b-os.5] applywarp raw T2 → T1 grid (1-step spline)"
applywarp --rel --interp=spline \
    --in="$RAW_T2" \
    --ref="$T1" \
    --premat="$WD/ADCB.mat" \
    --out="$OUT/T2_to_T1.nii.gz"
cp "$WD/ADCB.mat" "$OUT/T2_to_T1.mat"

# Recompute bias field, T1_restore, T2_restore
echo "[02b-os.6] recompute bias_field, T1_restore, T2_restore"
fslmaths "$T1" -mul "$OUT/T2_to_T1.nii.gz" -sqrt -abs "$WD/_bias_raw.nii.gz" -odt float
fslmaths "$WD/_bias_raw.nii.gz" -s 4 "$WD/_bias_sm.nii.gz"
MEAN=$(fslstats "$WD/_bias_sm.nii.gz" -k "$WD/_bias_sm.nii.gz" -M | awk '{print $1}')
echo "      mean(bias_field, smoothed nonzero) = $MEAN"
fslmaths "$WD/_bias_sm.nii.gz" -div $MEAN "$OUT/bias_field.nii.gz"
fslmaths "$T1"                  -div "$OUT/bias_field.nii.gz" "$OUT/T1_restore.nii.gz"
fslmaths "$OUT/T2_to_T1.nii.gz" -div "$OUT/bias_field.nii.gz" "$OUT/T2_restore.nii.gz"

rm -f "$WD/_bias_raw.nii.gz" "$WD/_bias_sm.nii.gz"

echo "[02b-onestep] done. preproc/ now uses HCP one-step interpolation."
echo "Step 01 MI version backed up to _backup_MI/."
ls -la "$OUT" | grep -v "^d" | grep -v "^total"
