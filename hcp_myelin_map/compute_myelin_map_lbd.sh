#!/bin/bash
# Adapter: compute T1w/T2w myelin map for an lbd.sh subject layout.
#
# lbd.sh layout (input):
#   <subject>/T1/T1.nii.gz                 raw T1 (skull on, scanner space)
#   <subject>/T1/T1_bet_ero_coreg.nii.gz   T1 after BET+erode, coreg'd into DWI grid
#                                          (= the T1 fed to recon-all in lbd.sh)
#   <subject>/T1/diff2struct_bbr.mat       lbd's BBR mat: ref=T1_bet_ero, in=mean_b0
#                                          (FSL convention; we invert it to get T1→coregT1)
#   <subject>/T1/freesurfer/<id>/  or  <subject>/T1/recon_all_result/
#                                          FS subject dir (recon-all -T2 -T2pial DONE)
#   <subject>/T2/T2.nii.gz                 raw T2-SPACE (skull on, scanner space)
#
# Outputs:
#   <subject>/myelin_map/                  full myelin pipeline outputs
#                                          (mirrors derivatives/myelin_map/<id>/ layout)
#
# Strategy:
#   1) Build a temporary MYELIN_PROJECT_ROOT under <subject>/myelin_map/_workspace/
#      with rawdata/<id>/ and derivatives/freesurfer/<id>/ symlinks pointing into
#      the lbd subject dir.
#   2) Hand-write step 01's outputs (since lbd already coreg'd; we compose
#      T2→T1 with T1→coregT1 and resample raw T2 once into coregT1 grid).
#   3) Run our pipeline steps 02b → 03 → 04 → 05a → 06 → 07 → 08 → 05b under
#      that temporary root.
#   4) Symlink the per-subject derivatives dir to <subject>/myelin_map/.
#
# Skull-strip note:
#   T1_bet_ero_coreg has NO skull. Registering raw T2 (skull on) directly to it
#   via MI gives bad cost. So we register raw T2 → raw T1 (both skull on) first,
#   then compose with the precomputed T1→coregT1 transform that lbd.sh already
#   built (inverse of diff2struct_bbr.mat).
#
# Prerequisites done by lbd.sh:
#   - T1_bet_ero_coreg.nii.gz exists
#   - diff2struct_bbr.mat exists (FSL .mat from lbd's BBR step)
#   - recon-all has been run with -T2 <T2_in_coregT1> -T2pial
#     (so that mri/transforms/T2raw.lta and mri/orig/T2raw.mgz exist)
#
# Usage:
#   bash compute_myelin_map_lbd.sh <subject_dir> <subject_id>
#
# Env:
#   MYELIN_PIPELINE_DIR    where the hcp_myelin_map/ scripts live
#                          (default: dirname of this script)
#   FREESURFER_HOME        default /usr/local/freesurfer/8.2.0
#   HCP_PIPELINES_DIR      passes through to step 06/07 (HCPpipelines templates)

set -eo pipefail

if [ "$#" -ne 2 ]; then
    echo "usage: $0 <subject_dir> <subject_id>" >&2
    exit 1
fi

SUBJECT_DIR="$1"
SUBJECT_ID="$2"

PIPELINE_DIR="${MYELIN_PIPELINE_DIR:-$(dirname "$(readlink -f "$0")")}"
export FREESURFER_HOME="${FREESURFER_HOME:-/usr/local/freesurfer/8.2.0}"
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

T1_RAW="$SUBJECT_DIR/T1/T1.nii.gz"
T1_COREG="$SUBJECT_DIR/T1/T1_bet_ero_coreg.nii.gz"
DIFF2STRUCT="$SUBJECT_DIR/T1/diff2struct_bbr.mat"
T2_RAW="$SUBJECT_DIR/T2/T2.nii.gz"

# Locate FS subject dir (lbd moves it after QC pass)
FS_SUBJ=""
for cand in "$SUBJECT_DIR/T1/recon_all_result" "$SUBJECT_DIR/T1/freesurfer/$SUBJECT_ID"; do
    if [ -d "$cand" ] && [ -f "$cand/mri/transforms/T2raw.lta" ]; then
        FS_SUBJ="$cand"
        break
    fi
done

# ---------- input validation ----------
[ -f "$T1_RAW"      ] || { echo "ERROR: missing $T1_RAW" >&2; exit 1; }
[ -f "$T1_COREG"    ] || { echo "ERROR: missing $T1_COREG" >&2; exit 1; }
[ -f "$DIFF2STRUCT" ] || { echo "ERROR: missing $DIFF2STRUCT (lbd's diff2struct_bbr.mat)" >&2; exit 1; }
[ -f "$T2_RAW"      ] || { echo "ERROR: missing $T2_RAW (place raw T2-SPACE there)" >&2; exit 1; }
if [ -z "$FS_SUBJ" ]; then
    echo "ERROR: cannot find FS subject dir with mri/transforms/T2raw.lta." >&2
    echo "  Re-run lbd.sh with: recon-all ... -T2 <T2_in_coregT1> -T2pial" >&2
    echo "  Looked in:" >&2
    echo "    $SUBJECT_DIR/T1/recon_all_result/" >&2
    echo "    $SUBJECT_DIR/T1/freesurfer/$SUBJECT_ID/" >&2
    exit 1
fi

OUT="$SUBJECT_DIR/myelin_map"
WS="$OUT/_workspace"          # temp MYELIN_PROJECT_ROOT
WS_RAW="$WS/rawdata/$SUBJECT_ID"
WS_DERIV_FS="$WS/derivatives/freesurfer"
WS_DERIV_MM="$WS/derivatives/myelin_map/$SUBJECT_ID"
mkdir -p "$WS_RAW" "$WS_DERIV_FS" "$WS_DERIV_MM/preproc"

echo "[lbd-adapter] subject=$SUBJECT_ID"
echo "  T1_RAW   = $T1_RAW"
echo "  T1_COREG = $T1_COREG"
echo "  T2_RAW   = $T2_RAW"
echo "  FS_SUBJ  = $FS_SUBJ"
echo "  OUT      = $OUT"

# ---------- 1) symlink raw inputs into expected layout ----------
# Pipeline globs for *MPRAGE* / *t2_spc* — name links accordingly.
# T1 in coregT1 grid (this is what FS used as -i, so this is the "T1 reference"
# for our pipeline).
ln -sfn "$T1_COREG" "$WS_RAW/${SUBJECT_ID}_MPRAGE.nii.gz"
ln -sfn "$T2_RAW"   "$WS_RAW/${SUBJECT_ID}_t2_spc.nii.gz"
ln -sfn "$FS_SUBJ"  "$WS_DERIV_FS/$SUBJECT_ID"

# ---------- 2) hand-build step 01 outputs (T2 → coregT1, single interp) ----------
# Compose: M_T2→coregT1 = M_T2→T1raw  ·  M_T1raw→coregT1
#                                       (= inv(diff2struct_bbr.mat))
PREPROC="$WS_DERIV_MM/preproc"
echo "[lbd-adapter] step-01 substitute: T2 → T1_raw (MI), then compose with T1→coregT1"

# 2a) MI register raw T2 to raw T1 (both skull-on)
flirt -in "$T2_RAW" -ref "$T1_RAW" \
      -dof 6 -cost normmi -searchcost normmi -interp spline \
      -omat "$PREPROC/T2_to_T1raw.mat" \
      -out "$PREPROC/T2_to_T1raw.nii.gz"

# 2b) inverse of diff2struct → struct2diff (T1_raw/T1_bet_ero → coregT1)
convert_xfm -omat "$PREPROC/T1_to_coregT1.mat" -inverse "$DIFF2STRUCT"

# 2c) compose: T2 → coregT1 = (T1→coregT1) ∘ (T2→T1)
#     FSL convert_xfm -concat A B yields A ∘ B (apply B first, then A)
convert_xfm -omat "$PREPROC/T2_to_T1.mat" \
            -concat "$PREPROC/T1_to_coregT1.mat" "$PREPROC/T2_to_T1raw.mat"

# 2d) write the T1 reference (= coregT1) and a single-interp T2_to_T1
cp "$T1_COREG" "$PREPROC/T1.nii.gz"
applywarp --rel --interp=spline \
          --in="$T2_RAW" --ref="$T1_COREG" \
          --premat="$PREPROC/T2_to_T1.mat" \
          --out="$PREPROC/T2_to_T1.nii.gz"

# 2e) bias_field, T1_restore, T2_restore (sqrt(T1·T2), match step 01's output)
fslmaths "$PREPROC/T1.nii.gz" -mul "$PREPROC/T2_to_T1.nii.gz" -sqrt -abs \
         "$PREPROC/_bias_raw.nii.gz" -odt float
fslmaths "$PREPROC/_bias_raw.nii.gz" -s 4 "$PREPROC/_bias_sm.nii.gz"
MEAN=$(fslstats "$PREPROC/_bias_sm.nii.gz" -k "$PREPROC/_bias_sm.nii.gz" -M | awk '{print $1}')
fslmaths "$PREPROC/_bias_sm.nii.gz" -div $MEAN "$PREPROC/bias_field.nii.gz"
fslmaths "$PREPROC/T1.nii.gz"       -div "$PREPROC/bias_field.nii.gz" "$PREPROC/T1_restore.nii.gz"
fslmaths "$PREPROC/T2_to_T1.nii.gz" -div "$PREPROC/bias_field.nii.gz" "$PREPROC/T2_restore.nii.gz"
rm -f "$PREPROC/_bias_raw.nii.gz" "$PREPROC/_bias_sm.nii.gz"

# ---------- 3) run our pipeline under the temp project root ----------
export MYELIN_PROJECT_ROOT="$WS"

echo "[lbd-adapter] running step 02b (HCP one-step interp using FS T2raw.lta)"
bash "$PIPELINE_DIR/02b_extract_fs_bbr_t2.sh" "$SUBJECT_ID"

echo "[lbd-adapter] running step 03 (FS surfaces → GIFTI + ribbon + midthickness)"
bash "$PIPELINE_DIR/03_convert_surfaces.sh" "$SUBJECT_ID"

echo "[lbd-adapter] running step 04 (T1/T2 ratio → ribbon → -myelin-style)"
bash "$PIPELINE_DIR/04_myelin_map.sh" "$SUBJECT_ID"

echo "[lbd-adapter] running step 05a (Glasser 2 SD outlier correction)"
python3 "$PIPELINE_DIR/05_outlier_correction.py" "$SUBJECT_ID"

echo "[lbd-adapter] running step 06 (native → fs_LR 164k)"
rm -rf "$WS_DERIV_MM/fs_LR_164k"
bash "$PIPELINE_DIR/06_resample_to_fs_LR.sh" "$SUBJECT_ID"

echo "[lbd-adapter] running step 07 (Conte69 reference-based BC)"
bash "$PIPELINE_DIR/07_myelin_map_bc.sh" "$SUBJECT_ID"

echo "[lbd-adapter] running step 08 (BC → native mesh)"
bash "$PIPELINE_DIR/08_resample_bc_to_native.sh" "$SUBJECT_ID"

echo "[lbd-adapter] running step 05b (export VTK)"
python3 "$PIPELINE_DIR/05_export_vtk.py" "$SUBJECT_ID"

# ---------- 4) expose outputs at <subject>/myelin_map/ ----------
# Move the per-subject derivatives content one level up so users see
# preproc/, anat/, fs_LR_164k/, vtk/, *.func.gii directly in myelin_map/.
echo "[lbd-adapter] exposing outputs under $OUT/"
shopt -s dotglob nullglob
for entry in "$WS_DERIV_MM"/*; do
    base=$(basename "$entry")
    [ "$base" = "_workspace" ] && continue
    rm -rf "$OUT/$base"
    mv "$entry" "$OUT/$base"
done
shopt -u dotglob nullglob

# Clean workspace symlinks (keep the directory in case user re-runs)
rm -f "$WS_RAW/${SUBJECT_ID}_MPRAGE.nii.gz" "$WS_RAW/${SUBJECT_ID}_t2_spc.nii.gz"
rm -f "$WS_DERIV_FS/$SUBJECT_ID"
rmdir "$WS_RAW" "$WS_DERIV_FS" "$WS_DERIV_MM" 2>/dev/null || true
rmdir "$WS/rawdata" "$WS/derivatives/myelin_map" "$WS/derivatives/freesurfer" "$WS/derivatives" "$WS" 2>/dev/null || true

echo "[lbd-adapter] done. Outputs:"
echo "  $OUT/{L,R}.MyelinMap_BC_refMean.native.func.gii   ★"
echo "  $OUT/fs_LR_164k/MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii"
echo "  $OUT/vtk/${SUBJECT_ID}_both_midthickness_myelin.vtp"
