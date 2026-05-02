#!/bin/bash
# Step 3: Convert FreeSurfer surfaces to GIFTI + compute midthickness + ribbon labels.
#
# This produces all the geometry/anatomy files that step 04 (myelin map) needs.
#
# Inputs (from step 02):
#   ${SUBJECTS_DIR}/<subject>/surf/{lh,rh}.{white,pial,thickness,sphere.reg}
#   ${SUBJECTS_DIR}/<subject>/mri/ribbon.mgz
#   ${SUBJECTS_DIR}/<subject>/label/{lh,rh}.cortex.label
#
# Outputs (under derivatives/myelin_map/<subject>/anat/):
#   ribbon.nii.gz                — cortical ribbon labels (LGM=3, RGM=42, LWM=2, RWM=41)
#   {L,R}.white.surf.gii         — white matter surface
#   {L,R}.pial.surf.gii          — pial surface
#   {L,R}.midthickness.surf.gii  — average of white & pial (where myelin maps live)
#   {L,R}.thickness.shape.gii    — cortical thickness, native vertices
#   {L,R}.cortex.shape.gii       — cortex ROI mask (1=cortex, 0=medial wall)

set -eo pipefail

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <subject_id>"
    exit 1
fi

SUBJECT="$1"
PROJECT_ROOT="${MYELIN_PROJECT_ROOT:-/media/tong/hdd_2/data/myelin_map}"
export SUBJECTS_DIR="${PROJECT_ROOT}/derivatives/freesurfer"
ANAT="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/anat"
T1_REF="${PROJECT_ROOT}/derivatives/myelin_map/${SUBJECT}/preproc/T1.nii.gz"

mkdir -p "$ANAT"

export FREESURFER_HOME=/usr/local/freesurfer/8.2.0
source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null 2>&1 || true

FS_SUBJ_DIR="${SUBJECTS_DIR}/${SUBJECT}"
if [ ! -d "$FS_SUBJ_DIR" ]; then
    echo "ERROR: $FS_SUBJ_DIR not found. Run step 02 first." >&2
    exit 1
fi

echo "[03] subject=${SUBJECT}"
echo "     FS_SUBJ_DIR = $FS_SUBJ_DIR"
echo "     ANAT out    = $ANAT"

# 1. ribbon.mgz -> ribbon.nii.gz, resampled to T1 reference space
echo "[03.1] ribbon.mgz -> nii.gz (in T1 space)"
mri_convert --resample_type nearest \
    --reslice_like "$T1_REF" \
    "${FS_SUBJ_DIR}/mri/ribbon.mgz" "${ANAT}/ribbon.nii.gz"

# 2. Convert surfaces (white, pial, sphere.reg) to GIFTI
#    FS surfaces are in "tkregister" space relative to mri/orig.mgz.
#    mris_convert with --to-scanner adjusts to scanner coords (matching T1.nii.gz).
for hemi_pair in lh:L rh:R; do
    HEMI_FS="${hemi_pair%:*}"
    HEMI="${hemi_pair#*:}"
    echo "[03.2] $HEMI_FS -> $HEMI: surfaces"

    for surf in white pial; do
        mris_convert --to-scanner \
            "${FS_SUBJ_DIR}/surf/${HEMI_FS}.${surf}" \
            "${ANAT}/${HEMI}.${surf}.surf.gii"
    done

    # 3. midthickness = average of white and pial (this is where myelin samples)
    echo "[03.3] $HEMI: midthickness = avg(white, pial)"
    wb_command -surface-average \
        "${ANAT}/${HEMI}.midthickness.surf.gii" \
        -surf "${ANAT}/${HEMI}.white.surf.gii" \
        -surf "${ANAT}/${HEMI}.pial.surf.gii"

    # 4. thickness, cortex.label -> shape GIFTI
    echo "[03.4] $HEMI: thickness, cortex.label"
    # mris_convert -c auto-prefixes the output with the source hemi tag (lh./rh.).
    # Rename to our hemisphere convention afterwards.
    mris_convert -c \
        "${FS_SUBJ_DIR}/surf/${HEMI_FS}.thickness" \
        "${FS_SUBJ_DIR}/surf/${HEMI_FS}.white" \
        "${ANAT}/${HEMI}.thickness.shape.gii"
    if [ -f "${ANAT}/${HEMI_FS}.${HEMI}.thickness.shape.gii" ]; then
        mv "${ANAT}/${HEMI_FS}.${HEMI}.thickness.shape.gii" "${ANAT}/${HEMI}.thickness.shape.gii"
    fi

    # cortex.label -> binary metric (1=cortex vertex, 0=medial wall) on white surface
    mri_label2label \
        --srcsubject "$SUBJECT" --srclabel "${FS_SUBJ_DIR}/label/${HEMI_FS}.cortex.label" \
        --trgsubject "$SUBJECT" --trglabel "${ANAT}/${HEMI_FS}.cortex.label" \
        --hemi "$HEMI_FS" --regmethod surface 2>/dev/null || \
        cp "${FS_SUBJ_DIR}/label/${HEMI_FS}.cortex.label" "${ANAT}/${HEMI_FS}.cortex.label"

    # Build a metric: 1 on cortex vertices, 0 elsewhere
    python3 -c "
import numpy as np
import nibabel as nib

# Read the .label file: lines after header, col 0 is vertex index
label_path = '${ANAT}/${HEMI_FS}.cortex.label'
with open(label_path) as f:
    lines = f.readlines()
# Skip first 2 lines (#!ascii / count); rest have vertex indices
verts = []
for line in lines[2:]:
    parts = line.strip().split()
    if parts:
        verts.append(int(parts[0]))
verts = np.array(verts, dtype=int)

# Load white surface to get vertex count
surf = nib.load('${ANAT}/${HEMI}.white.surf.gii')
n_vertices = surf.darrays[0].data.shape[0]

mask = np.zeros(n_vertices, dtype=np.float32)
mask[verts] = 1.0

# Build a GIFTI metric with one darray
darr = nib.gifti.GiftiDataArray(
    data=mask,
    intent='NIFTI_INTENT_NORMAL',
    datatype='NIFTI_TYPE_FLOAT32',
)
gii = nib.gifti.GiftiImage(darrays=[darr])
nib.save(gii, '${ANAT}/${HEMI}.cortex.shape.gii')
print(f'  cortex mask: {int(mask.sum())} / {n_vertices} vertices')
"
done

echo "[03] done. Outputs:"
ls -la "$ANAT"
