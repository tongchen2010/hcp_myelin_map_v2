# Myelin Map Pipeline — Step-by-Step Reference

**Project:** `/media/tong/hdd_2/data/myelin_map/`
**Tested subject:** `26799_2`

For a quick start see `README.md`. This document covers each step in detail.

---

## Pipeline DAG

```
rawdata/<subject>/T1, T2
        │
        ▼
[01]  01_register_t2_to_t1.sh         FSL flirt MI initial T2→T1 (rough)
        │
        ▼
[02]  02_recon_all.sh                  FreeSurfer recon-all -all -T2pial (4-5h)
        │   internally runs bbregister, saves mri/T2.prenorm.mgz
        ▼
[02b] 02b_extract_fs_bbr_t2.sh         Concat MI + conform + bbregister into one
        │   FSL matrix; apply to raw T2 with single spline interp (HCP one-step)
        ▼
[03]  03_convert_surfaces.sh           FS surfaces → GIFTI, midthickness, ribbon
        │
        ▼
[04]  04_myelin_map.sh                 T1/T2 ratio → ribbon → -myelin-style → 4mm smooth
        │
        ▼
[05a] 05_outlier_correction.py         Glasser 2011 ±2 SD vertex outlier replace
        │
        ▼
[06]  06_resample_to_fs_LR.sh          Native mesh → fs_LR 164k
        │
        ▼
[07]  07_myelin_map_bc.sh              Conte69 reference-based bias correction
        │
        ▼
[08]  08_resample_bc_to_native.sh      BC → native mesh
        │
        ▼
[05b] 05_export_vtk.py                 Export ParaView .vtp
```

## Per-step inputs / outputs

### 01 — `01_register_t2_to_t1.sh <subject>`

**Inputs:**
- `rawdata/<subject>/*MPRAGE*.nii.gz`
- `rawdata/<subject>/*t2_spc*.nii.gz`

**Outputs (under `derivatives/myelin_map/<subject>/preproc/`):**
- `T1.nii.gz` — T1 working copy
- `T2_to_T1.nii.gz` — T2 in T1 space (MI alignment, will be overwritten by 02b)
- `T2_to_T1.mat` — flirt rigid xform
- `bias_field.nii.gz` — sqrt(T1·T2) smoothed + normalized
- `T1_restore.nii.gz`, `T2_restore.nii.gz` — bias-corrected

**Method:** `flirt -dof 6 -cost normmi -interp spline` (Glasser 2011 paper).

---

### 02 — `02_recon_all.sh <subject>`

**Inputs:**
- `preproc/T1.nii.gz`
- `preproc/T2_to_T1.nii.gz` (from step 01)

**Outputs (under `derivatives/freesurfer/<subject>/`):**
- Full FS subject directory (mri/, surf/, label/, ...)
- `mri/T2.prenorm.mgz` — T2 BBR-aligned to T1 conformed, **pre-normalization** (used by 02b)
- `mri/T2.mgz` — same after FS intensity normalization
- `mri/transforms/T2raw.lta` — FS BBR transform
- `surf/{lh,rh}.{white,pial,thickness,sphere.reg}` — surfaces
- `mri/ribbon.mgz`, `mri/aparc+aseg.mgz`

**Command:** `recon-all -all -T2pial -openmp 32` (FS 8.2 with ML acceleration).

**Time:** 4-5 hours on Ryzen 9 7950X.

---

### 02b — `02b_extract_fs_bbr_t2.sh <subject>`

**Inputs:**
- `preproc/T1.nii.gz`
- `preproc/T2_to_T1.mat` (step 01's MI matrix, raw T2 → T1.nii.gz)
- `derivatives/freesurfer/<subject>/mri/orig/{001.mgz,T2raw.mgz}`
- `derivatives/freesurfer/<subject>/mri/transforms/T2raw.lta` (FS bbregister)
- `rawdata/<subject>/*t2_spc*.nii.gz` (raw T2, **never previously interpolated**)

**Method:** HCP one-step interpolation. Builds 4 FSL matrices and concatenates:
```
A = step 01 MI mat                  (raw T2 → T1.nii.gz)
B = T1.nii.gz → 001.mgz             (orientation, flirt -nosearch)
C = T2raw.lta refinement            (lta_convert)
D = inverse(B)                      (convert_xfm -inverse)

M_combined = A · D · C · B
applywarp --interp=spline --in=raw_T2 --ref=T1 --premat=M_combined
```
Single spline resampling of the raw T2 — no cumulative blurring.

**Outputs (overwrites step 01's outputs):**
- `T2_to_T1.nii.gz` — FS BBR-aligned, single-interp (raw intensity preserved)
- `T2_to_T1.mat` — combined `M_combined` matrix (raw T2 → T1.nii.gz)
- `bias_field.nii.gz`, `T1_restore.nii.gz`, `T2_restore.nii.gz` — recomputed
- Step 01 MI version backed up in `_backup_MI/`
- Intermediate matrices in `_onestep/` (B, C, D, CB, DCB, ADCB)

**Why:** FS bbregister uses the WM surface (sub-voxel accuracy) — strictly more
accurate than FSL flirt-bbr (voxel-level WM mask). On our test data FS-BBR
yielded native MyelinMap max=1.91 vs MI's 17.19 (R hemi outlier cluster).
One-step interp vs naive 4-interp `T2.prenorm.mgz` reslice: 1-step preserves
~15-30% more dynamic range (native MyelinMap max), wider T2 intensity range,
and matches HCP CreateMyelinMaps.sh policy.

---

### 03 — `03_convert_surfaces.sh <subject>`

**Inputs:** FS subject directory + T1.nii.gz reference grid

**Outputs (under `derivatives/myelin_map/<subject>/anat/`):**
- `ribbon.nii.gz` — cortical ribbon labels (3=L_GM, 42=R_GM, 2=L_WM, 41=R_WM) in T1 space
- `{L,R}.{white,pial,midthickness}.surf.gii` — surfaces
- `{L,R}.thickness.shape.gii` — cortical thickness (mm)
- `{L,R}.cortex.shape.gii` — 1=cortex vertex, 0=medial wall

**Tools:** `mri_convert`, `mris_convert`, `wb_command -surface-average` (for midthickness).

---

### 04 — `04_myelin_map.sh <subject>`

The HCP `CreateMyelinMaps.sh` core algorithm.

**Outputs (under `derivatives/myelin_map/<subject>/`):**
- `T1wDividedByT2w.nii.gz` — whole-volume T1/T2 ratio
- `T1wDividedByT2w_ribbon.nii.gz` — masked to cortical GM only
- `{L,R}.MyelinMap.native.func.gii` — surface myelin map per hemisphere
- `{L,R}.SmoothedMyelinMap.native.func.gii` — + 4mm FWHM surface smoothing
- `MyelinMap.dscalar.nii`, `SmoothedMyelinMap.dscalar.nii` — joined CIFTI for wb_view

**Three core wb_command operations:**
```
wb_command -volume-math "(T1/T2) * (ribbon == GM)" out.nii.gz
wb_command -volume-to-surface-mapping out.nii.gz midthickness.surf.gii ... -myelin-style ribbon thickness sigma
wb_command -metric-smoothing midthickness.surf.gii MyelinMap.func.gii sigma SmoothedMyelinMap.func.gii -roi cortex.shape.gii
```

---

### 05a — `05_outlier_correction.py <subject>`

Glasser 2011 paper's surface-level outlier correction:
- For each vertex: compare myelin and thickness with mean ± SD over 10-step neighborhood
- If both `|z_myelin| > 2` AND `|z_thickness| > 2`: replace with neighbor weighted average

**Outputs:** `{L,R}.MyelinMap_OC.native.func.gii`, `{L,R}.SmoothedMyelinMap_OC.native.func.gii`,
`MyelinMap_OC.dscalar.nii`, `SmoothedMyelinMap_OC.dscalar.nii`.

---

### 06 — `06_resample_to_fs_LR.sh <subject>`

Native mesh → fs_LR 164k (group atlas space).

**Bridge:**
- Subject's `lh.sphere.reg` (FS, in fsaverage space)
- HCP template `fs_LR-deformed_to-fsaverage.{L,R}.sphere.164k_fs_LR.surf.gii`
- Both in fsaverage space → wb_command can resample between them.

**Outputs:** `derivatives/myelin_map/<subject>/fs_LR_164k/`
- `{L,R}.MyelinMap.164k_fs_LR.func.gii`, `{L,R}.SmoothedMyelinMap.164k_fs_LR.func.gii`
- `MyelinMap.164k_fs_LR.dscalar.nii`, `SmoothedMyelinMap.164k_fs_LR.dscalar.nii`
  (medial-wall-masked via HCP `atlasroi.164k_fs_LR.shape.gii`)

---

### 07 — `07_myelin_map_bc.sh <subject>`

Reference-based bias correction (HCP `MyelinMap_BC.sh` algorithm):

```
Bias_raw    = Individual − Reference        (Conte69 atlas)
Bias_smooth = surface_smooth(Bias_raw, sigma = √200 ≈ 14.14 mm)
Individual_BC = Individual − Bias_smooth
```

Run twice with different reference normalization:
- **`indMean`**: rescale Reference to match Individual's mean (preserves Individual's scale)
- **`refMean`**: use Reference as-is, forces Individual to HCP scale (mean ≈ 1.32) ★

**Outputs:**
- `MyelinMap_BC_indMean.164k_fs_LR.dscalar.nii`
- `MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii` ★ (recommended)
- + smoothed versions
- `BiasField_indMean.164k_fs_LR.dscalar.nii`, `BiasField_refMean.164k_fs_LR.dscalar.nii`

---

### 08 — `08_resample_bc_to_native.sh <subject>`

Reverse of step 06: bring BC maps back to native mesh.

**Outputs:** `derivatives/myelin_map/<subject>/{L,R}.MyelinMap_BC_*.native.func.gii`

---

### 05b — `05_export_vtk.py <subject>`

Export native midthickness surface + all per-vertex metrics as ParaView `.vtp`.

**Output:** `derivatives/myelin_map/<subject>/vtk/`
- `<subject>_L_midthickness_myelin.vtp`
- `<subject>_R_midthickness_myelin.vtp`
- `<subject>_both_midthickness_myelin.vtp` ★ (combined L+R)

**Scalars per vertex:** `MyelinMap`, `SmoothedMyelinMap`, `MyelinMap_OC`,
`SmoothedMyelinMap_OC`, `MyelinMap_BC_indMean`, `MyelinMap_BC_refMean`,
`SmoothedMyelinMap_BC_indMean`, `SmoothedMyelinMap_BC_refMean`, `Thickness`,
`CortexMask`, `Hemisphere`.

**ParaView usage:**
```bash
paraview <subject>_both_midthickness_myelin.vtp
```
Properties → Apply → Coloring → `SmoothedMyelinMap_BC_refMean`.

---

## QC scripts (in `../qc/`)

| Script | Purpose |
|--|--|
| `qc_step01.py <subj>` | T2→T1 alignment + bias field mosaic |
| `qc_myelin_map.py <subj>` | Surface 3D + histogram + volume slices |
| `qc_oc_comparison.py <subj>` | Outlier correction before/after |
| `qc_bc_comparison.py <subj>` | Ours raw vs Conte69 vs BC indMean vs BC refMean |
| `qc_three_way_registration.py <subj>` | MI vs FS-BBR vs FSL-BBR three-way comparison |

---

## Comparison: this pipeline vs HCP

| Step | HCP | Our pipeline |
|------|-----|--------------|
| Gradient distortion correction | gradunwarp | (skipped — needs scanner calibration) |
| ACPC alignment | FLIRT to MNI 0.7mm | (skipped — recon-all does talairach internally) |
| Brain extraction | FNIRT-based | (skipped — FS synthstrip does it) |
| Readout distortion | fieldmap or SE-EPI | (skipped — no fieldmap available) |
| **T2→T1 initial** | epi_reg flirt-bbr | flirt MI (step 01) |
| **T2→T1 refined** | FS bbregister inside recon-all + concat | FS bbregister, T2.prenorm.mgz extracted (step 02b) |
| recon-all | recon-all.v6.hires (FS 6) | recon-all -all -T2pial (FS 8.2 with ML accel) |
| native → fs_LR | MSMSulc to 32k | sphere.reg + bridge to 164k |
| **CreateMyelinMaps core** | wb_command -myelin-style + 4mm smooth | identical |
| Glasser 2011 1-SD voxel filter | (HCP dropped it) | not used |
| Glasser 2011 2-SD vertex filter | (HCP dropped it) | step 05a (we kept it) |
| **MyelinMap_BC** | Conte69 reference @ 32k | Conte69 reference @ 164k (step 07) |

**Final myelin map mean tracks Conte69 atlas: 1.32 ✓** (HCP-equivalent absolute scale).
