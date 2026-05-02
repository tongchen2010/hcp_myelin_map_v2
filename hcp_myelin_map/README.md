# Myelin Map Pipeline

Single-subject T1w/T2w myelin map pipeline. Implements the algorithm from
**Glasser & Van Essen 2011** (J. Neurosci.) with HCP-style refinements
(reference-based bias correction, FS-internal BBR registration).

## Quick start

```bash
# Process one subject end-to-end (~5 hours, dominated by recon-all):
bash run_full_pipeline.sh <subject_id>

# Re-run only the downstream steps (after editing registration / surfaces):
bash run_downstream_after_registration.sh <subject_id>

# Skip recon-all if it's already done for this subject:
bash run_full_pipeline.sh <subject_id> --skip-recon-all
```

Subject ID = directory name under `rawdata/`. Example: `26799_2`.

## Required input layout

```
PROJECT_ROOT/rawdata/<subject>/
    *MPRAGE*.nii.gz     # T1, ~1mm isotropic
    *t2_spc*.nii.gz     # T2-SPACE, ~1-1.1mm isotropic
```

## Outputs

```
PROJECT_ROOT/derivatives/myelin_map/<subject>/
    preproc/                                # bias-corrected T1, T2_to_T1, etc.
    anat/                                   # FS surfaces in GIFTI + ribbon mask
    {L,R}.MyelinMap_BC_refMean.native.func.gii        # ★ the main output (HCP scale)
    {L,R}.SmoothedMyelinMap_BC_refMean.native.func.gii
    fs_LR_164k/MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii  # CIFTI for wb_view
    vtk/<subject>_both_midthickness_myelin.vtp         # ParaView
```

## Pipeline steps

| # | Script | What it does | Time |
|---|--------|--------------|------|
| 01 | `01_register_t2_to_t1.sh` | FSL flirt MI 6-DOF, rough T2→T1 (input to recon-all) | ~30s |
| 02 | `02_recon_all.sh` | FreeSurfer recon-all -all -T2pial | **~4-5h** |
| 02b | `02b_extract_fs_bbr_t2.sh` | Concat MI+conformed+bbregister into one FSL matrix; resample raw T2 once (HCP one-step) | ~30s |
| 03 | `03_convert_surfaces.sh` | FS surfaces → GIFTI, compute midthickness, ribbon mask | ~2min |
| 04 | `04_myelin_map.sh` | T1/T2 ratio → ribbon → volume-to-surface myelin-style → 4mm smooth | ~30s |
| 05a | `05_outlier_correction.py` | Glasser 2011 ±2 SD vertex outlier replacement | ~1min |
| 06 | `06_resample_to_fs_LR.sh` | Native mesh → fs_LR 164k via FS sphere.reg | ~30s |
| 07 | `07_myelin_map_bc.sh` | Conte69 reference-based bias correction | ~1min |
| 08 | `08_resample_bc_to_native.sh` | BC maps back to native mesh | ~30s |
| 05b | `05_export_vtk.py` | Export .vtp PolyData with all metrics for ParaView | ~10s |

## Why two registrations (01 then 02b)?

Chicken-and-egg: BBR needs a WM surface (from FreeSurfer), but FreeSurfer needs
a T2 already aligned to T1. So:

1. **Step 01** does a quick MI registration → feeds it to recon-all
2. **Step 02** runs recon-all, which internally re-registers T2 with bbregister
   (more accurate, sub-voxel)
3. **Step 02b** concatenates step 01's MI matrix with FS's bbregister refinement
   (`mri/transforms/T2raw.lta`) into a single FSL matrix and resamples the **raw
   T2 exactly once** with spline interpolation, replacing step 01's output

This matches HCP's approach: PreFreeSurfer does an initial epi_reg flirt-bbr,
then FreeSurfer's internal bbregister refines it, then CreateMyelinMaps
postpends the refinement onto the initial transform and applies the combined
warp once. We tested a naive "reslice T2.prenorm.mgz" version that does 4
sequential interpolations instead — it adds ~0.4 mm of extra blur and yields
~15-30% lower native MyelinMap peaks. Archived at
`_archive/02b_extract_fs_bbr_t2_4interp_DEPRECATED.sh`.

## Why not literal HCP `epi_reg` flirt-bbr?

We tried (see `_archive/01c_hcp_fsl_bbr_FAILED.sh`). On AMD Zen4 it ran 4 hours
and converged to a wrong rotation. See
`derivatives/qc/<subject>/REGISTRATION_COMPARISON_REPORT.md` for a full
three-way comparison (MI vs FS-BBR vs FSL-BBR).

## QC

In `../qc/`:
- `qc_step01.py` — T2→T1 alignment + bias field
- `qc_myelin_map.py` — surface 3D + histogram + volume slices
- `qc_oc_comparison.py` — outlier correction before/after
- `qc_bc_comparison.py` — ours vs Conte69 reference
- `qc_three_way_registration.py` — three registration methods compared

## Dependencies

- FreeSurfer 8.2 at `/usr/local/freesurfer/8.2.0/` (uses `mri_synthstrip`,
  `mri_synthseg`, `mri_synthmorph` for ML-accelerated recon-all)
- FSL 6.0+ on PATH (`flirt`, `applywarp`, `fslmaths`, `fslstats`)
- Connectome Workbench (`wb_command`)
- HCPpipelines repo at `/home/tong/HCPpipelines/` (only used for templates:
  fs_LR resample spheres + Conte69 reference)
- Python with `nibabel`, `numpy`, `matplotlib`, `pyvista` (for QC + VTK export)

## License

Pipeline scripts: free to use/modify.
Underlying tools: FreeSurfer (academic license), FSL (open source), Workbench (open source).
