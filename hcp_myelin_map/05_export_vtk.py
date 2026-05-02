"""Step 5: Export myelin map as VTK PolyData (.vtp) for ParaView.

Produces:
    derivatives/myelin_map/<subject>/vtk/<subject>_{L,R}_midthickness_myelin.vtp
    derivatives/myelin_map/<subject>/vtk/<subject>_both_midthickness_myelin.vtp  (combined)

Each .vtp has vertex point_data:
    MyelinMap          — raw native myelin map
    SmoothedMyelinMap  — FWHM 4mm smoothed version
    Thickness          — cortical thickness (mm)
    CortexMask         — 1=cortex vertex, 0=medial wall
    Hemisphere         — 0=L, 1=R (only on combined file)

Usage:
    python 05_export_vtk.py <subject_id>
"""
import sys
import os
from pathlib import Path

import nibabel as nib
import numpy as np
import pyvista as pv

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))


def load_gifti_surface(path):
    g = nib.load(str(path))
    coords = g.darrays[0].data.astype(np.float32)
    faces = g.darrays[1].data.astype(np.int64)
    return coords, faces


def load_gifti_metric(path):
    return nib.load(str(path)).darrays[0].data.astype(np.float32)


def hemi_to_polydata(coords, faces, scalars: dict) -> pv.PolyData:
    """Build a pyvista PolyData with one or more vertex scalar arrays."""
    # pyvista wants faces as flat array: [3, v0, v1, v2, 3, v0, v1, v2, ...]
    n_faces = faces.shape[0]
    pv_faces = np.empty((n_faces, 4), dtype=np.int64)
    pv_faces[:, 0] = 3
    pv_faces[:, 1:] = faces
    pv_faces = pv_faces.flatten()

    mesh = pv.PolyData(coords, pv_faces)
    for name, arr in scalars.items():
        mesh.point_data[name] = arr
    return mesh


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    subject = sys.argv[1]
    subj_dir = PROJECT_ROOT / "derivatives" / "myelin_map" / subject
    anat = subj_dir / "anat"
    vtk_dir = subj_dir / "vtk"
    vtk_dir.mkdir(parents=True, exist_ok=True)

    # Optional metrics (only added if file exists)
    optional_files = [
        "MyelinMap_OC", "SmoothedMyelinMap_OC",
        "MyelinMap_BC_indMean", "SmoothedMyelinMap_BC_indMean",
        "MyelinMap_BC_refMean", "SmoothedMyelinMap_BC_refMean",
    ]

    hemi_meshes = {}
    for HEMI in ("L", "R"):
        coords, faces = load_gifti_surface(anat / f"{HEMI}.midthickness.surf.gii")
        myelin = load_gifti_metric(subj_dir / f"{HEMI}.MyelinMap.native.func.gii")
        myelin_sm = load_gifti_metric(subj_dir / f"{HEMI}.SmoothedMyelinMap.native.func.gii")
        thickness = load_gifti_metric(anat / f"{HEMI}.thickness.shape.gii")
        cortex = load_gifti_metric(anat / f"{HEMI}.cortex.shape.gii")

        scalars = {
            "MyelinMap": myelin,
            "SmoothedMyelinMap": myelin_sm,
            "Thickness": thickness,
            "CortexMask": cortex.astype(np.float32),
        }
        for kind in optional_files:
            f = subj_dir / f"{HEMI}.{kind}.native.func.gii"
            if f.exists():
                scalars[kind] = load_gifti_metric(f)

        mesh = hemi_to_polydata(coords, faces, scalars)
        out = vtk_dir / f"{subject}_{HEMI}_midthickness_myelin.vtp"
        mesh.save(str(out))
        n_v = mesh.n_points
        n_f = mesh.n_cells
        print(f"  {HEMI}: {n_v} vertices, {n_f} faces -> {out}")
        hemi_meshes[HEMI] = mesh

    # Combined L+R, with Hemisphere scalar to color/filter
    L = hemi_meshes["L"]
    R = hemi_meshes["R"]
    L.point_data["Hemisphere"] = np.zeros(L.n_points, dtype=np.float32)
    R.point_data["Hemisphere"] = np.ones(R.n_points, dtype=np.float32)
    combined = L.merge(R)
    out_both = vtk_dir / f"{subject}_both_midthickness_myelin.vtp"
    combined.save(str(out_both))
    print(f"  combined: {combined.n_points} vertices, {combined.n_cells} faces -> {out_both}")
    print()
    print("To open in ParaView:")
    print(f"  paraview {out_both}")
    print("Then in ParaView: Properties panel -> Coloring -> SmoothedMyelinMap")


if __name__ == "__main__":
    main()
