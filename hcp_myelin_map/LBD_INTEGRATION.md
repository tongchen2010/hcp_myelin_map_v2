# Integrating the myelin map pipeline into `lbd.sh`

This document describes the exact changes to make in `lbd.sh` so that each
subject also gets a T1w/T2w cortical myelin map.

## Prerequisites

For each subject directory `<subject>/`, you must add a T2-SPACE acquisition:

```
<subject>/
├── DTI/                 # existing
├── T1/                  # existing
├── T2/                  # NEW
│   └── T2.nii.gz        # raw T2-SPACE, ~1 mm isotropic, skull-on
├── atlas/               # existing
└── myelin_map/          # NEW (auto-created on output)
```

The fixed filename is `T2.nii.gz` — same convention as `T1/T1.nii.gz`.

## Code changes

### Change 1 — at the top of `process_subject()`, add T2 dir variable

After `T1dir=${subject_dir}/T1` (around line 14), add:

```bash
    T2dir=${subject_dir}/T2
```

### Change 2 — register T2 to coregT1 BEFORE recon-all

`T1_bet_ero_coreg.nii.gz` is **skull-stripped**. Registering raw skull-on T2
directly to it via MI gives unstable cost. So we compose two transforms:

  T2 → raw T1 (both skull-on, MI works well) — call `M_T2toT1`
  raw T1 → coregT1 (= inverse of `diff2struct_bbr.mat`)

Insert this block **after** the `mrconvert ${T1dir}/T1_bet_ero_coreg.mif ...
T1_bet_ero_coreg.nii.gz` line (around line 129) and **before** the recon-all
block:

```bash
    # ---------- T2 → coregT1 (for recon-all -T2 -T2pial) ----------
    if [ -f "${T2dir}/T2.nii.gz" ]; then
        echo "[T2] composing T2 → T1_raw → coregT1 transforms"
        # 1) MI: raw T2 → raw T1 (both skull on)
        flirt -in ${T2dir}/T2.nii.gz -ref ${T1dir}/T1.nii.gz \
              -dof 6 -cost normmi -searchcost normmi -interp spline \
              -omat ${T2dir}/T2_to_T1raw.mat \
              -out ${T2dir}/T2_to_T1raw.nii.gz
        # 2) inverse of lbd's diff2struct_bbr.mat → struct2diff (T1 → coregT1)
        convert_xfm -omat ${T1dir}/struct2diff_bbr.mat \
                    -inverse ${T1dir}/diff2struct_bbr.mat
        # 3) compose: T2 → coregT1 = (T1→coregT1) ∘ (T2→T1)
        convert_xfm -omat ${T2dir}/T2_to_coregT1.mat \
                    -concat ${T1dir}/struct2diff_bbr.mat ${T2dir}/T2_to_T1raw.mat
        # 4) single-spline resample of raw T2 into coregT1 grid
        applywarp --rel --interp=spline \
                  --in=${T2dir}/T2.nii.gz \
                  --ref=${T1dir}/T1_bet_ero_coreg.nii.gz \
                  --premat=${T2dir}/T2_to_coregT1.mat \
                  --out=${T2dir}/T2_to_coregT1.nii.gz
    fi
```

### Change 3 — add `-T2` and `-T2pial` to recon-all

Find the existing recon-all call (around line 138):

```bash
    recon-all -sd "$FS_SD" -s "$SUBJECT_ID" \
                -i "${T1dir}/T1_bet_ero_coreg.nii.gz" \
                -all -parallel -openmp 8
```

Replace with:

```bash
    if [ -f "${T2dir}/T2_to_coregT1.nii.gz" ]; then
        recon-all -sd "$FS_SD" -s "$SUBJECT_ID" \
                    -i "${T1dir}/T1_bet_ero_coreg.nii.gz" \
                    -T2 "${T2dir}/T2_to_coregT1.nii.gz" \
                    -T2pial \
                    -all -parallel -openmp 8
    else
        recon-all -sd "$FS_SD" -s "$SUBJECT_ID" \
                    -i "${T1dir}/T1_bet_ero_coreg.nii.gz" \
                    -all -parallel -openmp 8
    fi
```

For subjects whose `recon-all -all` already finished WITHOUT `-T2`, you can
incrementally add T2 instead of redoing everything (~1.5 h instead of 4-5 h):

```bash
    recon-all -sd "$FS_SD" -s "$SUBJECT_ID" \
              -T2 "${T2dir}/T2_to_coregT1.nii.gz" \
              -T2pial -autorecon-pial -openmp 8
```

`-T2pial` writes `mri/transforms/T2raw.lta` and `mri/orig/T2raw.mgz`,
which our step 02b consumes.

### Change 4 — call `compute_myelin_map_lbd.sh` after recon-all + QC move

After the existing block that moves FS output into `recon_all_result/`
(around line 354 `Moved to ${DEST_DIR}`) and before the gyralnet section,
add:

```bash
    # ---------- Myelin Map (T1w/T2w) ----------
    if [ -f "${T2dir}/T2.nii.gz" ]; then
        echo "[myelin] computing T1w/T2w myelin map"
        bash /path/to/code/hcp_myelin_map/compute_myelin_map_lbd.sh \
             "${subject_dir}" "${SUBJECT_ID}"
    else
        echo "[myelin] no T2 found at ${T2dir}/T2.nii.gz — skipping myelin map"
    fi
```

Replace `/path/to/code/hcp_myelin_map/` with wherever this repo lives on
your machine.

## Outputs

After a successful run, the subject directory has:

```
<subject>/myelin_map/
├── preproc/                           # T1, T2_to_T1, bias_field, ...
├── anat/                              # GIFTI surfaces + ribbon + thickness
├── {L,R}.MyelinMap_BC_refMean.native.func.gii         ★ main output
├── {L,R}.SmoothedMyelinMap_BC_refMean.native.func.gii
├── fs_LR_164k/                        # CIFTI in HCP atlas space
│   └── MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii
└── vtk/
    └── <subject>_both_midthickness_myelin.vtp        # ParaView
```

Mean MyelinMap_BC_refMean ≈ 1.32 (HCP/Conte69 absolute scale).

## Sanity check before running on a batch

For ONE subject, run lbd.sh end-to-end with the changes, then verify:

```bash
# 1) FS recon-all wrote T2raw artifacts:
ls <subject>/T1/recon_all_result/mri/transforms/T2raw.lta
ls <subject>/T1/recon_all_result/mri/orig/T2raw.mgz

# 2) Myelin map plausible mean (cortex vertices only):
python -c "
import nibabel as nib
import numpy as np
m = nib.load('<subject>/myelin_map/L.MyelinMap_BC_refMean.native.func.gii').darrays[0].data
c = nib.load('<subject>/myelin_map/anat/L.cortex.shape.gii').darrays[0].data > 0.5
print(f'mean = {m[c].mean():.2f}, max = {m[c].max():.2f}')
"
# Expect: mean ≈ 1.30-1.35, max < ~3
```

If `mean` is wildly off (e.g. >5 or <0.5), the registration is wrong — most
likely because lbd's `diff2struct_bbr.mat` was bad for that subject. Visualize
`<subject>/myelin_map/preproc/T2_to_T1.nii.gz` overlaid on
`T1_bet_ero_coreg.nii.gz` in `mrview` to confirm.
