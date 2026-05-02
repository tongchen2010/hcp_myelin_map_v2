"""Inject myelin map values into lbd.sh's native FS VTK files as PointData scalars.

After this runs, lbd.sh's `resample_single_subject.py -t 163842` will carry the
myelin scalars along when it resamples to 163842 vertices, so gyralnet /
3-hinge analysis sees myelin as a per-vertex feature.

Vertex correspondence is exact:
  FreeSurfer native lh.white order
  == mris_convert lh.white.vtk order            (mris_convert preserves vertex order)
  == myelin map L.*.native.func.gii darrays[0].data order

Inputs (all assumed to exist):
  <fs_subj>/surf/{lh,rh}.white.vtk             (lbd line 156-157)
  <fs_subj>/surf/{lh,rh}.pial.vtk              (lbd line 162-163)
  <fs_subj>/surf/{lh,rh}.white.scanner.vtk     (lbd line 166-167)
  <fs_subj>/surf/{lh,rh}.pial.scanner.vtk      (lbd line 172-173)
  <subject_dir>/myelin_map/{L,R}.*.native.func.gii   (compute_myelin_map_lbd.sh output)

Adds these PointData arrays (per hemisphere) to each .vtk:
  MyelinMap                       raw T1/T2 ratio
  SmoothedMyelinMap               + 4mm FWHM smoothing
  MyelinMap_OC                    after Glasser 2 SD outlier replace
  SmoothedMyelinMap_OC
  MyelinMap_BC_indMean            BC, individual mean preserved
  MyelinMap_BC_refMean            BC, HCP scale (~1.32)        ★
  SmoothedMyelinMap_BC_indMean
  SmoothedMyelinMap_BC_refMean
  Thickness                       cortical thickness (mm)
  CortexMask                      1=cortex vertex, 0=medial wall

Usage:
    python inject_myelin_into_lbd_vtk.py <subject_dir> <fs_subj_dir>

  <subject_dir>   = lbd's per-subject root (contains T1/, T2/, myelin_map/, ...)
  <fs_subj_dir>   = FreeSurfer subject dir (contains surf/lh.white.vtk, etc.)
                    typically <subject_dir>/T1/freesurfer/<id> before lbd's
                    QC-passed move to <subject_dir>/T1/recon_all_result/.
"""

from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import nibabel as nib

try:
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
except ImportError:
    print("ERROR: python-vtk is required. Install with: pip install vtk", file=sys.stderr)
    sys.exit(1)


# (gifti basename suffix, vtk array name)
METRIC_MAP = [
    ("MyelinMap.native.func.gii",                   "MyelinMap"),
    ("SmoothedMyelinMap.native.func.gii",           "SmoothedMyelinMap"),
    ("MyelinMap_OC.native.func.gii",                "MyelinMap_OC"),
    ("SmoothedMyelinMap_OC.native.func.gii",        "SmoothedMyelinMap_OC"),
    ("MyelinMap_BC_indMean.native.func.gii",        "MyelinMap_BC_indMean"),
    ("MyelinMap_BC_refMean.native.func.gii",        "MyelinMap_BC_refMean"),
    ("SmoothedMyelinMap_BC_indMean.native.func.gii", "SmoothedMyelinMap_BC_indMean"),
    ("SmoothedMyelinMap_BC_refMean.native.func.gii", "SmoothedMyelinMap_BC_refMean"),
]
ANAT_MAP = [
    ("thickness.shape.gii", "Thickness"),
    ("cortex.shape.gii",    "CortexMask"),
]


def load_gifti_metric(path: Path) -> np.ndarray:
    return nib.load(str(path)).darrays[0].data.astype(np.float32)


def read_vtk_polydata(path: Path) -> vtk.vtkPolyData:
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.ReadAllNormalsOn()
    reader.ReadAllTensorsOn()
    reader.ReadAllFieldsOn()
    reader.Update()
    return reader.GetOutput()


def write_vtk_polydata(poly: vtk.vtkPolyData, path: Path) -> None:
    writer = vtk.vtkPolyDataWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(poly)
    writer.SetFileTypeToASCII()  # match lbd's existing vtk style
    writer.Write()


def add_pointdata_array(poly: vtk.vtkPolyData, name: str, data: np.ndarray) -> None:
    n_pts = poly.GetNumberOfPoints()
    if data.shape[0] != n_pts:
        raise ValueError(
            f"vertex count mismatch for '{name}': "
            f"vtk has {n_pts} points but data has {data.shape[0]}"
        )
    arr = numpy_to_vtk(np.ascontiguousarray(data.astype(np.float32)), deep=True)
    arr.SetName(name)
    # Replace if it already exists (idempotent re-runs)
    pd = poly.GetPointData()
    existing = pd.GetArray(name)
    if existing is not None:
        pd.RemoveArray(name)
    pd.AddArray(arr)


def inject_hemisphere(
    subject_dir: Path,
    fs_subj: Path,
    hemi_lbd: str,        # 'lh' or 'rh' (lbd's vtk filenames)
    hemi_myelin: str,     # 'L'  or 'R'  (myelin map's func.gii filenames)
) -> None:
    myelin_dir = subject_dir / "myelin_map"
    anat_dir = myelin_dir / "anat"

    # Collect all per-vertex metrics into a dict
    metrics: dict[str, np.ndarray] = {}
    for fname_suffix, vtk_name in METRIC_MAP:
        gii = myelin_dir / f"{hemi_myelin}.{fname_suffix}"
        if gii.exists():
            metrics[vtk_name] = load_gifti_metric(gii)
        else:
            print(f"  [warn] missing {gii.name}, skipping {vtk_name}")
    for fname_suffix, vtk_name in ANAT_MAP:
        gii = anat_dir / f"{hemi_myelin}.{fname_suffix}"
        if gii.exists():
            metrics[vtk_name] = load_gifti_metric(gii)
        else:
            print(f"  [warn] missing {gii.name}, skipping {vtk_name}")

    if not metrics:
        print(f"  [{hemi_lbd}] no metrics found, skipping")
        return

    # Inject into each native vtk
    surf_dir = fs_subj / "surf"
    targets = [
        surf_dir / f"{hemi_lbd}.white.vtk",
        surf_dir / f"{hemi_lbd}.pial.vtk",
        surf_dir / f"{hemi_lbd}.white.scanner.vtk",
        surf_dir / f"{hemi_lbd}.pial.scanner.vtk",
    ]
    for vtk_path in targets:
        if not vtk_path.exists():
            print(f"  [skip] {vtk_path.name} (not found — lbd's mris_convert may not have run yet)")
            continue
        poly = read_vtk_polydata(vtk_path)
        for name, data in metrics.items():
            add_pointdata_array(poly, name, data)
        write_vtk_polydata(poly, vtk_path)
        print(f"  [{hemi_lbd}] injected {len(metrics)} arrays into {vtk_path.name}")


def main() -> int:
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        return 1
    subject_dir = Path(sys.argv[1]).resolve()
    fs_subj = Path(sys.argv[2]).resolve()

    if not (subject_dir / "myelin_map").is_dir():
        print(f"ERROR: {subject_dir}/myelin_map/ not found — run compute_myelin_map_lbd.sh first",
              file=sys.stderr)
        return 1
    if not (fs_subj / "surf").is_dir():
        print(f"ERROR: {fs_subj}/surf/ not found", file=sys.stderr)
        return 1

    print(f"[inject] subject_dir = {subject_dir}")
    print(f"[inject] fs_subj     = {fs_subj}")
    inject_hemisphere(subject_dir, fs_subj, "lh", "L")
    inject_hemisphere(subject_dir, fs_subj, "rh", "R")
    print("[inject] done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
