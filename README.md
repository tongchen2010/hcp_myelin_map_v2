# Myelin Map Pipeline

Single-subject T1w/T2w cortical myelin map pipeline implementing the
**Glasser & Van Essen 2011** (J. Neurosci.) algorithm with HCP-style
refinements:

- FreeSurfer 8.2 recon-all (ML-accelerated synthstrip / synthseg / synthmorph)
- FreeSurfer-internal **bbregister** for T2→T1 registration
- HCP **one-step** spline interpolation (single resampling of raw T2)
- HCP `CreateMyelinMaps` core (`wb_command -volume-to-surface-mapping -myelin-style`)
- Glasser 2011 ±2 SD surface vertex outlier correction
- HCP `MyelinMap_BC` reference-based bias correction against Conte69 atlas

Final output: native + fs_LR 164k surface myelin maps that match HCP scale
(mean ≈ 1.32) and a ParaView-ready `.vtp` PolyData.

---

## Repository layout

```
.
├── README.md                         # this file
├── hcp_myelin_map/                   # myelin map pipeline scripts (run these)
│   ├── README.md
│   ├── PIPELINE_STEPS.md             # per-step inputs/outputs reference
│   ├── LBD_INTEGRATION.md            # how to plug into lbd-style pipelines
│   ├── 01_register_t2_to_t1.sh
│   ├── 02_recon_all.sh
│   ├── 02b_extract_fs_bbr_t2.sh      # canonical: HCP one-step interp
│   ├── 03_convert_surfaces.sh
│   ├── 04_myelin_map.sh
│   ├── 05_outlier_correction.py
│   ├── 05_export_vtk.py
│   ├── 06_resample_to_fs_LR.sh
│   ├── 07_myelin_map_bc.sh
│   ├── 08_resample_bc_to_native.sh
│   ├── compute_myelin_map_lbd.sh        # adapter for lbd-style subject layouts
│   ├── inject_myelin_into_lbd_vtk.py    # writes myelin scalars into lbd's vtks
│   ├── run_full_pipeline.sh             # master driver (standalone usage)
│   ├── run_downstream_after_registration.sh
│   └── _archive/                        # deprecated experiments
├── lbd.sh                            # original LBD DTI/fiber pipeline (no myelin)
├── lbd_with_myelin_map.sh            # lbd.sh + myelin map integration (5 hooks)
├── qc/                               # QC plots and reports
│   ├── qc_step01.py                  # T2→T1 alignment + bias field
│   ├── qc_myelin_map.py              # surface 3D + histogram
│   ├── qc_oc_comparison.py           # outlier correction before/after
│   ├── qc_bc_comparison.py           # ours vs Conte69 reference
│   ├── qc_three_way_registration.py  # MI vs FS-BBR vs FSL-BBR
│   └── qc_interp_comparison.py       # 4-interp vs 1-interp (HCP)
└── samples/
    └── rawdata/SUB-EXAMPLE/          # sample input layout (see its README)
```

---

## Input folder format

The pipeline expects subjects under `<PROJECT_ROOT>/rawdata/<subject_id>/`.
Two NIfTI files per subject — a T1 (MPRAGE) and a T2 (T2-SPACE) — discovered
by filename glob:

```
<PROJECT_ROOT>/rawdata/<subject_id>/
├── *MPRAGE*.nii.gz                  ← T1
└── *t2_spc*.nii.gz                  ← T2 (fallback: *t2*spc*, *T2*)
```

See `samples/rawdata/SUB-EXAMPLE/README.md` for full requirements
(resolution, isotropy, optional `.json` sidecars).

### Output folders auto-created

After a full run, the pipeline produces:

```
<PROJECT_ROOT>/
├── rawdata/<subject>/                  # your input (untouched)
├── derivatives/
│   ├── freesurfer/<subject>/           # full FS subject dir (recon-all)
│   ├── myelin_map/<subject>/           # all myelin outputs
│   │   ├── preproc/                    # T1, T2_to_T1, bias_field, etc.
│   │   ├── anat/                       # GIFTI surfaces, ribbon, thickness
│   │   ├── {L,R}.MyelinMap_BC_refMean.native.func.gii         ★ main output
│   │   ├── {L,R}.SmoothedMyelinMap_BC_refMean.native.func.gii
│   │   ├── fs_LR_164k/                 # CIFTI in HCP atlas space
│   │   └── vtk/                        # ParaView .vtp files
│   └── qc/<subject>/                   # PNG mosaics + reports
└── code/                               # this repository
```

---

## Quick start

```bash
# Edit PROJECT_ROOT at the top of each script (currently hardcoded —
# see "Configuration" below). Then:

# Drop your data into rawdata/<subject_id>/ matching the format above.
# Then process one subject end-to-end (~5 hours, dominated by recon-all):
bash hcp_myelin_map/run_full_pipeline.sh <subject_id>

# Already have FreeSurfer? Skip the 4-5h recon-all:
bash hcp_myelin_map/run_full_pipeline.sh <subject_id> --skip-recon-all

# Re-run just the post-registration steps (after editing 02b only):
bash hcp_myelin_map/run_downstream_after_registration.sh <subject_id>

# Or, for LBD-style subject layout (DTI + fiber + myelin map all-in-one):
bash lbd_with_myelin_map.sh
```

---

## Configuration

`PROJECT_ROOT` is **env-overridable** — the default is hardcoded in every
script, but you can point at a different project root by exporting:

```bash
export MYELIN_PROJECT_ROOT=/path/to/your/project_root
```

Or to permanently change the default, replace the hardcoded path:

```bash
OLD="/media/tong/hdd_2/data/myelin_map"
NEW="/path/to/your/project_root"
grep -rl "$OLD" hcp_myelin_map qc | xargs sed -i "s|$OLD|$NEW|g"
```

Other paths to check (also hardcoded inside scripts):

| Variable | Default | Where |
|---|---|---|
| `FREESURFER_HOME` | `/usr/local/freesurfer/8.2.0` | `02_recon_all.sh`, `02b_*.sh` |
| HCPpipelines templates | `/home/tong/HCPpipelines` | `06_*.sh`, `07_*.sh` |
| FSL | discovered via `$FSLDIR` / `PATH` | implicit |
| `wb_command` | discovered via `PATH` | implicit |

---

## Dependencies

- **FreeSurfer 8.2** at `/usr/local/freesurfer/8.2.0/`
  (uses `mri_synthstrip`, `mri_synthseg`, `mri_synthmorph` for ML-accelerated
  recon-all)
- **FSL 6.0+** on `PATH` (`flirt`, `applywarp`, `fslmaths`, `fslstats`,
  `convert_xfm`)
- **Connectome Workbench** (`wb_command`)
- **HCPpipelines** repo cloned somewhere
  (https://github.com/Washington-University/HCPpipelines) — only used for
  templates: fs_LR resample spheres + Conte69 atlas reference.
- **Python 3.10+** with: `nibabel`, `numpy`, `matplotlib`, `pyvista`
  (the last only for VTK export).

Tested on Ubuntu 22.04, AMD Ryzen 9 7950X, 64 GB RAM. Recon-all takes
~4-5 hours; everything else combined ~5 minutes.

---

## What's special about this pipeline

| Step | HCP minimal pipeline | This pipeline |
|---|---|---|
| Gradient distortion correction | gradunwarp | skipped (needs scanner calibration) |
| ACPC alignment | FLIRT to MNI 0.7 mm | skipped (FS does talairach internally) |
| Brain extraction | FNIRT-based | skipped (FS synthstrip) |
| Readout distortion | fieldmap / SE-EPI | skipped (no fieldmap available) |
| **T2→T1 initial** | epi_reg flirt-bbr | flirt MI (step 01) |
| **T2→T1 refined** | FS bbregister inside recon-all + concat | **FS bbregister + HCP one-step interp** (step 02b) |
| recon-all | recon-all.v6.hires (FS 6) | recon-all -all -T2pial (**FS 8.2 ML accel**) |
| native → fs_LR | MSMSulc to 32k | sphere.reg + bridge to **164k** |
| CreateMyelinMaps core | wb_command myelin-style + 4 mm smooth | identical |
| Glasser 2011 ±2 SD vertex filter | dropped by HCP | **kept** (step 05a) |
| MyelinMap_BC | Conte69 reference @ 32k | **Conte69 reference @ 164k** (step 07) |

Final myelin map mean tracks Conte69 atlas: **1.32 ✓** (HCP-equivalent absolute scale).

---

## Citation / references

- Glasser MF, Van Essen DC (2011). *Mapping human cortical areas in vivo based
  on myelin content as revealed by T1- and T2-weighted MRI.* J Neurosci.
  31(32):11597-11616.
- Glasser MF et al. (2013). *The minimal preprocessing pipelines for the
  Human Connectome Project.* NeuroImage 80:105-124.
- HCPpipelines: https://github.com/Washington-University/HCPpipelines

---

## License

Pipeline scripts: free to use / modify (MIT-style — drop a citation if useful).
Underlying tools (FreeSurfer / FSL / Workbench / HCPpipelines) carry their own licenses.
