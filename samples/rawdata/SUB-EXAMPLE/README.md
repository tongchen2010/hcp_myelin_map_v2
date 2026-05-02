# Sample subject input layout

Place exactly two NIfTI files here per subject. The pipeline globs by filename
substrings (case-sensitive on Linux):

| Modality | Required substring | Example filename |
|---|---|---|
| T1 (MPRAGE / 3D T1w) | `MPRAGE` | `sub01_MPRAGE_ADNI_P2_<acqdate>_7.nii.gz` |
| T2 (3D T2w-SPACE / SPC) | `t2_spc` (preferred) | `sub01_t2_spc_ns_sag_p2_iso_<acqdate>_4.nii.gz` |
| T2 (fallback) | `t2*spc` or `T2*` | `sub01_T2w_SPACE.nii.gz` |

The matching glob priority (in order) is:
```
*MPRAGE*.nii.gz                                  # T1
*t2_spc*.nii.gz, *t2*spc*.nii.gz, *T2*.nii.gz    # T2 (first match wins)
```

## Quality requirements

- **T1**: ~1 mm isotropic (0.7–1.0 mm), good GM/WM contrast, defaced or skull-on
  (the pipeline brain-strips internally via FreeSurfer's `mri_synthstrip`).
- **T2**: ~1 mm isotropic 3D acquisition (T2-SPACE / SPC). 2D HASTE / TSE works
  but yields blurrier myelin maps. **Avoid** anisotropic T2 (e.g. 4 mm slices).
- Both volumes from the **same scanning session** (or close in time) — the
  pipeline does not correct for inter-session bias differences.
- DICOM-converted `.json` sidecars are optional (BIDS-style); the pipeline
  does not read them.

## Folder per subject

```
SUB-EXAMPLE/
├── SUB-EXAMPLE_MPRAGE_*.nii.gz   # T1
├── SUB-EXAMPLE_MPRAGE_*.json     # optional, ignored by pipeline
├── SUB-EXAMPLE_t2_spc_*.nii.gz   # T2
└── SUB-EXAMPLE_t2_spc_*.json     # optional, ignored by pipeline
```

The subject ID is just the directory name. Use any string that is a valid
filesystem name and a valid FreeSurfer subject ID
(no spaces, ASCII alphanumerics + underscore + dash). Examples used:
`26799_2`, `13757`, `sub-01`, `HCP_100307`.

To populate this sample directory, drop your two NIfTI files in here, then run:

```bash
bash ../../../hcp_myelin_map/run_full_pipeline.sh SUB-EXAMPLE
```

(after fixing `PROJECT_ROOT` at the top of each script — see top-level
`README.md` for details).
