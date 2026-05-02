"""Glasser 2011 surface-level outlier correction (2 SD vs neighborhood).

Implements the second outlier-detection step from Glasser & Van Essen 2011:
    "Each vertex's cortical thickness and T1w/T2w values were compared with
    the mean values of the neighbors within 10 steps across the surface.
    If the values of both the cortical thickness and the T1w/T2w exceeded
    2 SDs from the mean, it was assumed that an error had occurred...
    These values were replaced by a Gaussian-weighted average of their
    neighbors using a geodesic distance weighting. Only vertices having
    cortical thickness values and T1w/T2w values <2 SDs from the mean were
    included in the Gaussian weighted average (FWHM ≈ 4 mm)."

Notes:
  - Uses graph distance (10 mesh steps) as in the paper, not literal geodesic.
  - Conjunction (AND) of thickness AND myelin exceeding 2 SD is intentionally
    conservative — keeps high-myelin / variable-thickness areas like V1/M1.

Usage:
    python 05_outlier_correction.py <subject_id>

Outputs:
    {L,R}.MyelinMap_OC.native.func.gii        — outlier-corrected raw map
    {L,R}.SmoothedMyelinMap_OC.native.func.gii — outlier-corrected then 4mm smoothed
    MyelinMap_OC.dscalar.nii, SmoothedMyelinMap_OC.dscalar.nii
"""
import sys
import subprocess
import os
from pathlib import Path

import nibabel as nib
import numpy as np

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))


def load_metric(p: Path) -> np.ndarray:
    return nib.load(str(p)).darrays[0].data.astype(np.float64)


def save_metric(arr: np.ndarray, p: Path):
    darr = nib.gifti.GiftiDataArray(
        data=arr.astype(np.float32),
        intent="NIFTI_INTENT_NORMAL",
        datatype="NIFTI_TYPE_FLOAT32",
    )
    nib.save(nib.gifti.GiftiImage(darrays=[darr]), str(p))


def build_neighbors(faces: np.ndarray, n_vertices: int) -> list[np.ndarray]:
    """Return per-vertex array of immediate (1-step) neighbors."""
    adj = [set() for _ in range(n_vertices)]
    for f in faces:
        a, b, c = f
        adj[a].update((b, c))
        adj[b].update((a, c))
        adj[c].update((a, b))
    return [np.array(sorted(s), dtype=np.int64) for s in adj]


def expand_neighbors(adj1: list[np.ndarray], k: int) -> list[np.ndarray]:
    """k-step neighborhood (graph BFS up to k hops, exclude self)."""
    n = len(adj1)
    out = []
    for start in range(n):
        visited = {start}
        frontier = {start}
        for _ in range(k):
            next_front = set()
            for v in frontier:
                next_front.update(adj1[v].tolist())
            next_front -= visited
            visited.update(next_front)
            frontier = next_front
            if not frontier:
                break
        visited.discard(start)
        out.append(np.array(sorted(visited), dtype=np.int64))
    return out


def correct_hemi(subject: str, HEMI: str, smooth_fwhm_mm: float = 4.0):
    subj_dir = PROJECT_ROOT / "derivatives" / "myelin_map" / subject
    anat = subj_dir / "anat"

    surf = nib.load(str(anat / f"{HEMI}.midthickness.surf.gii"))
    coords = surf.darrays[0].data.astype(np.float64)
    faces = surf.darrays[1].data.astype(np.int64)
    n_v = coords.shape[0]

    myelin = load_metric(subj_dir / f"{HEMI}.MyelinMap.native.func.gii")
    thickness = load_metric(anat / f"{HEMI}.thickness.shape.gii")
    cortex_mask = load_metric(anat / f"{HEMI}.cortex.shape.gii") > 0.5

    print(f"[{HEMI}] {n_v} vertices, {int(cortex_mask.sum())} cortex")
    print(f"[{HEMI}] before: myelin min={myelin.min():.2f} max={myelin.max():.2f}  median={np.median(myelin[cortex_mask]):.3f}")

    print(f"[{HEMI}] building 10-step neighborhood graph...")
    adj1 = build_neighbors(faces, n_v)
    adj10 = expand_neighbors(adj1, 10)

    print(f"[{HEMI}] computing per-vertex local mean/SD over 10-step neighborhood...")
    is_outlier = np.zeros(n_v, dtype=bool)
    local_mean_m = np.zeros(n_v)
    local_sd_m = np.zeros(n_v)
    local_mean_t = np.zeros(n_v)
    local_sd_t = np.zeros(n_v)

    for v in range(n_v):
        if not cortex_mask[v]:
            continue
        nbrs = adj10[v]
        if nbrs.size == 0:
            continue
        nbrs_cortex = nbrs[cortex_mask[nbrs]]
        if nbrs_cortex.size < 5:
            continue
        m_nb = myelin[nbrs_cortex]
        t_nb = thickness[nbrs_cortex]
        local_mean_m[v] = m_nb.mean()
        local_sd_m[v] = m_nb.std() + 1e-9
        local_mean_t[v] = t_nb.mean()
        local_sd_t[v] = t_nb.std() + 1e-9

    z_m = np.where(local_sd_m > 0, (myelin - local_mean_m) / local_sd_m, 0.0)
    z_t = np.where(local_sd_t > 0, (thickness - local_mean_t) / local_sd_t, 0.0)
    is_outlier = cortex_mask & (np.abs(z_m) > 2.0) & (np.abs(z_t) > 2.0)
    n_out = int(is_outlier.sum())
    print(f"[{HEMI}] outlier vertices (both |zM|>2 AND |zT|>2): {n_out}")

    print(f"[{HEMI}] replacing outliers with weighted neighbor avg (excluding other outliers)...")
    sigma_mm = smooth_fwhm_mm / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    corrected = myelin.copy()
    for v in np.where(is_outlier)[0]:
        nbrs = adj10[v]
        valid = nbrs[cortex_mask[nbrs] & ~is_outlier[nbrs]]
        if valid.size == 0:
            continue
        d = np.linalg.norm(coords[valid] - coords[v], axis=1)
        w = np.exp(-(d ** 2) / (2.0 * sigma_mm ** 2))
        if w.sum() < 1e-9:
            continue
        corrected[v] = float(np.sum(w * myelin[valid]) / np.sum(w))

    print(f"[{HEMI}] after:  myelin min={corrected.min():.2f} max={corrected.max():.2f}  median={np.median(corrected[cortex_mask]):.3f}")

    out_path = subj_dir / f"{HEMI}.MyelinMap_OC.native.func.gii"
    save_metric(corrected, out_path)
    print(f"[{HEMI}] -> {out_path}")
    return out_path


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    subject = sys.argv[1]
    subj_dir = PROJECT_ROOT / "derivatives" / "myelin_map" / subject
    anat = subj_dir / "anat"

    paths = {}
    for HEMI in ("L", "R"):
        paths[HEMI] = correct_hemi(subject, HEMI, smooth_fwhm_mm=4.0)

    smooth_fwhm = 4.0
    smooth_sigma = smooth_fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    print()
    print("[smooth] applying 4mm FWHM surface smoothing to corrected maps...")
    for HEMI in ("L", "R"):
        in_metric = paths[HEMI]
        out_metric = subj_dir / f"{HEMI}.SmoothedMyelinMap_OC.native.func.gii"
        midthick = anat / f"{HEMI}.midthickness.surf.gii"
        cortex_roi = anat / f"{HEMI}.cortex.shape.gii"
        subprocess.run([
            "wb_command", "-metric-smoothing",
            str(midthick), str(in_metric), f"{smooth_sigma}", str(out_metric),
            "-roi", str(cortex_roi),
        ], check=True)
        print(f"  -> {out_metric}")

    print("[cifti] joining hemis into CIFTI dscalar...")
    for kind in ("MyelinMap_OC", "SmoothedMyelinMap_OC"):
        out_cifti = subj_dir / f"{kind}.dscalar.nii"
        subprocess.run([
            "wb_command", "-cifti-create-dense-scalar", str(out_cifti),
            "-left-metric", str(subj_dir / f"L.{kind}.native.func.gii"),
            "-roi-left", str(anat / "L.cortex.shape.gii"),
            "-right-metric", str(subj_dir / f"R.{kind}.native.func.gii"),
            "-roi-right", str(anat / "R.cortex.shape.gii"),
        ], check=True)
        subprocess.run([
            "wb_command", "-cifti-palette",
            str(out_cifti), "MODE_AUTO_SCALE_PERCENTAGE", str(out_cifti),
            "-pos-percent", "4", "96",
            "-palette-name", "videen_style",
            "-disp-pos", "true", "-disp-neg", "false", "-disp-zero", "false",
        ], check=True)
        print(f"  -> {out_cifti}")


if __name__ == "__main__":
    main()
