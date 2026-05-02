#!/bin/bash
# Step 2: Run FreeSurfer 8.2 recon-all -all on T1 with T2 pial refinement.
#
# Inputs:
#   derivatives/myelin_map/<subject>/preproc/T1.nii.gz       (raw T1, no bias correction)
#   derivatives/myelin_map/<subject>/preproc/T2_to_T1.nii.gz (T2 in T1 space)
# Output:
#   derivatives/freesurfer/<subject>/  (full FreeSurfer subject directory)
#
# Notes:
#   - We pass the raw T1 (not T1_restore) because FS does its own bias correction
#     internally (mri_nu_correct via N3). Passing pre-bias-corrected T1 can confuse
#     FS's tissue intensity model.
#   - We use -T2pial for sharper pial surface placement, which improves myelin map
#     accuracy at cortical edges. (Equivalent to HCP's T2 pial refinement.)
#   - -openmp 32 uses all 32 threads on Ryzen 9 7950X.

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
PREPROC="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc"
export SUBJECTS_DIR="${PROJECT_ROOT}/derivatives/freesurfer"
LOG_DIR="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/logs"

mkdir -p "$SUBJECTS_DIR" "$LOG_DIR"

# Source FS 8.2 BEFORE set -e (FS env scripts have benign non-zero exits internally
# from MATLAB startup checks etc., which would falsely abort under set -e).
export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

set -eo pipefail

T1="${PREPROC}/T1.nii.gz"
T2="${PREPROC}/T2_to_T1.nii.gz"

if [ ! -f "$T1" ] || [ ! -f "$T2" ]; then
    echo "ERROR: missing T1 or T2 in $PREPROC. Run step 01 first." >&2
    exit 1
fi

echo "[02] subject=${SUBJECT}"
echo "     FS = $(recon-all --version)"
echo "     SUBJECTS_DIR = $SUBJECTS_DIR"
echo "     T1 = $T1"
echo "     T2 = $T2"
echo "     log = $LOG_DIR/recon-all.log"

# If subject dir already exists, refuse to overwrite (let user clean up explicitly)
if [ -d "${SUBJECTS_DIR}/${SUBJECT}" ]; then
    echo "ERROR: ${SUBJECTS_DIR}/${SUBJECT} already exists." >&2
    echo "Either rm -rf it, or pass a different subject id." >&2
    exit 1
fi

# Run recon-all -all with T2 pial refinement, full parallelism on 32 threads.
# This will take 2-4 hours.
recon-all \
    -subject "$SUBJECT" \
    -i "$T1" \
    -T2 "$T2" \
    -T2pial \
    -all \
    -openmp 32 \
    > "$LOG_DIR/recon-all.stdout.log" 2> "$LOG_DIR/recon-all.stderr.log"

echo "[02] recon-all finished. Output: ${SUBJECTS_DIR}/${SUBJECT}/"
ls "${SUBJECTS_DIR}/${SUBJECT}/" 2>/dev/null
