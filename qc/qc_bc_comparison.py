"""Compare myelin maps in fs_LR 164k space:
  - our raw (before BC)
  - Conte69 reference
  - BC_indMean (our scale preserved)
  - BC_refMean (forced to HCP scale)

Plots lateral views per hemi for each map + histograms.

Usage:
    python qc_bc_comparison.py <subject_id>
"""
import sys
import os
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))
HCP_ATLAS = Path("/home/tong/HCPpipelines/global/templates/standard_mesh_atlases")


import subprocess
import tempfile


def load_cifti_via_workbench(p):
    """Extract L and R metric arrays from a CIFTI dscalar via wb_command (avoids
    nibabel's CIFTI-v2-only limitation; Conte69 file is CIFTI v1)."""
    with tempfile.TemporaryDirectory() as td:
        l_gii = Path(td) / "L.func.gii"
        r_gii = Path(td) / "R.func.gii"
        subprocess.run([
            "wb_command", "-cifti-separate", str(p), "COLUMN",
            "-metric", "CORTEX_LEFT", str(l_gii),
            "-metric", "CORTEX_RIGHT", str(r_gii),
        ], check=True, capture_output=True)
        L = nib.load(str(l_gii)).darrays[0].data
        R = nib.load(str(r_gii)).darrays[0].data
    return L, R


def load_atlasroi_indices(hemi: str, n_total: int):
    """Indices of cortex (non-medial-wall) vertices for one hemi in 164k_fs_LR mesh."""
    roi = nib.load(str(HCP_ATLAS / f"{hemi}.atlasroi.164k_fs_LR.shape.gii")).darrays[0].data
    indices = np.where(roi > 0.5)[0]
    return roi, indices


def expand_to_full_mesh(values, atlas_indices, n_full=163842):
    """If `values` is already at full mesh length (medial wall has 0/NaN), pass through;
    otherwise place atlas-roi values back into full 163842-vertex mesh."""
    if len(values) == n_full:
        out = values.astype(np.float32).copy()
        # Replace medial-wall (zero) with NaN for cleaner visualization
        out[out == 0] = np.nan
        return out
    out = np.full(n_full, np.nan, dtype=np.float32)
    out[atlas_indices] = values
    return out


def render_surface(ax, coords, faces, values, vmin, vmax, view, cmap="hot"):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    v = values.astype(float)
    face_vals = np.nanmean(v[faces], axis=1)

    v0, v1, v2 = coords[faces[:, 0]], coords[faces[:, 1]], coords[faces[:, 2]]
    normals = np.cross(v1 - v0, v2 - v0)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-9

    view_dirs = {
        "lateral_L": np.array([-1.0, 0.0, 0.0]),
        "lateral_R": np.array([1.0, 0.0, 0.0]),
    }
    vd = view_dirs[view]
    light = np.clip(np.einsum("ij,j->i", normals, vd), 0, 1)
    light = 0.4 + 0.6 * light

    cm = plt.get_cmap(cmap)
    norm_vals = np.clip((face_vals - vmin) / (vmax - vmin), 0, 1)
    rgba = cm(norm_vals)
    rgba[..., :3] *= light[:, None]
    nan_mask = np.isnan(face_vals)
    rgba[nan_mask] = [0.6, 0.6, 0.6, 1.0]

    poly = Poly3DCollection(coords[faces], facecolors=rgba, edgecolors="none", linewidths=0)
    ax.add_collection3d(poly)
    margin = 5
    mn, mx = coords.min(axis=0) - margin, coords.max(axis=0) + margin
    ax.set_xlim(mn[0], mx[0]); ax.set_ylim(mn[1], mx[1]); ax.set_zlim(mn[2], mx[2])
    ax.set_box_aspect((mx - mn))
    ax.set_axis_off()
    ax.view_init(elev=0, azim=180 if view == "lateral_L" else 0)


def main():
    if len(sys.argv) != 2:
        print(__doc__); sys.exit(1)
    subject = sys.argv[1]
    fslr = PROJECT_ROOT / "derivatives" / "myelin_map" / subject / "fs_LR_164k"
    qc_dir = PROJECT_ROOT / "derivatives" / "qc" / subject

    # Load fs_LR sphere atlas as the surface mesh for visualization
    # Use deformed-to-fsaverage spheres (we have those) — they're at 164k_fs_LR mesh
    L_surf = nib.load(str(HCP_ATLAS / "resample_fsaverage" / "fs_LR-deformed_to-fsaverage.L.sphere.164k_fs_LR.surf.gii"))
    R_surf = nib.load(str(HCP_ATLAS / "resample_fsaverage" / "fs_LR-deformed_to-fsaverage.R.sphere.164k_fs_LR.surf.gii"))
    L_coords = L_surf.darrays[0].data
    L_faces = L_surf.darrays[1].data
    R_coords = R_surf.darrays[0].data
    R_faces = R_surf.darrays[1].data

    # Inflate sphere -> for nicer rendering, project to ellipsoid with anatomical-ish proportions.
    # Actually the sphere has reasonable shape for top-down view; let's just use it.
    # For a cleaner view, scale it so left and right separate.
    L_coords[:, 0] -= 60   # shift L to negative x
    R_coords[:, 0] += 60   # shift R to positive x

    L_roi, L_idx = load_atlasroi_indices("L", 163842)
    R_roi, R_idx = load_atlasroi_indices("R", 163842)
    nL, nR = len(L_idx), len(R_idx)

    # Load all 4 maps from CIFTI via wb_command (handles CIFTI v1 & v2)
    maps = {}
    files = {
        "Ours raw":      fslr / "MyelinMap.164k_fs_LR.dscalar.nii",
        "Conte69 ref":   HCP_ATLAS / "Conte69.MyelinMap_BC.164k_fs_LR.dscalar.nii",
        "Ours BC indMean (preserve scale)": fslr / "MyelinMap_BC_indMean.164k_fs_LR.dscalar.nii",
        "Ours BC refMean (HCP scale)":      fslr / "MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii",
    }
    for name, p in files.items():
        L, R = load_cifti_via_workbench(p)
        maps[name] = (L, R)

    # Decide vmin/vmax: per-map percentile (for fair visualization)
    fig = plt.figure(figsize=(20, 14))
    nrows = len(maps)
    ncols = 2  # L lateral, R lateral

    for r, (name, (L_vals, R_vals)) in enumerate(maps.items()):
        L_full = expand_to_full_mesh(L_vals, L_idx, 163842)
        R_full = expand_to_full_mesh(R_vals, R_idx, 163842)

        # 4-96 percentile per map (over cortex only)
        all_vals = np.concatenate([
            L_vals[~np.isnan(L_vals) & (L_vals != 0)],
            R_vals[~np.isnan(R_vals) & (R_vals != 0)],
        ])
        vmin = float(np.percentile(all_vals, 4))
        vmax = float(np.percentile(all_vals, 96))

        ax_l = fig.add_subplot(nrows, ncols, r * ncols + 1, projection="3d")
        render_surface(ax_l, L_coords, L_faces, L_full, vmin, vmax, "lateral_L")
        ax_l.set_title(f"{name} — L lateral\n[4-96%: {vmin:.2f}–{vmax:.2f}]  mean={all_vals.mean():.2f}",
                       fontsize=10)

        ax_r = fig.add_subplot(nrows, ncols, r * ncols + 2, projection="3d")
        render_surface(ax_r, R_coords, R_faces, R_full, vmin, vmax, "lateral_R")
        ax_r.set_title(f"{name} — R lateral", fontsize=10)

    fig.suptitle(f"{subject} — myelin map BC vs Conte69 (fs_LR 164k space)", fontsize=14, y=0.995)
    fig.tight_layout()
    out1 = qc_dir / f"{subject}_BC_vs_Conte69_comparison.png"
    fig.savefig(str(out1), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out1}")

    # Histograms
    fig, ax = plt.subplots(figsize=(10, 5))
    for name, (L_vals, R_vals) in maps.items():
        d = np.concatenate([L_vals, R_vals])
        d = d[(d > 0) & (d < 5)]
        ax.hist(d, bins=80, histtype="step", linewidth=2, label=f"{name}  mean={d.mean():.2f}")
    ax.set_xlabel("T1w/T2w myelin")
    ax.set_ylabel("# vertices (cortex, atlasroi)")
    ax.set_title(f"{subject} — myelin distribution comparison (clipped to 0–5)")
    ax.legend()
    out2 = qc_dir / f"{subject}_BC_vs_Conte69_histogram.png"
    fig.tight_layout()
    fig.savefig(str(out2), dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")


if __name__ == "__main__":
    main()
