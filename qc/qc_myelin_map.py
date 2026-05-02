"""QC for myelin map: render lateral/medial views per hemi + histogram + volume slice.

Usage:
    python qc_myelin_map.py <subject_id>
"""
import sys
import os
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))


def load_gifti_metric(path):
    g = nib.load(str(path))
    return g.darrays[0].data


def load_gifti_surface(path):
    g = nib.load(str(path))
    coords = g.darrays[0].data  # (V, 3)
    faces = g.darrays[1].data   # (F, 3)
    return coords, faces


def render_surface(ax, coords, faces, values, vmin, vmax, view, mask=None, cmap="viridis"):
    """Plot a triangulated surface, color by per-vertex values, simple lighting."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    # Mask out medial wall (vertices not in cortex ROI) by setting their values to NaN
    if mask is not None:
        v = values.astype(float).copy()
        v[mask < 0.5] = np.nan
    else:
        v = values.astype(float)

    # Per-face value = mean of its 3 vertices
    face_vals = np.nanmean(v[faces], axis=1)

    # Per-face normal for shading
    v0, v1, v2 = coords[faces[:, 0]], coords[faces[:, 1]], coords[faces[:, 2]]
    normals = np.cross(v1 - v0, v2 - v0)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-9

    # View direction: from camera
    view_dirs = {
        "lateral_L": np.array([-1.0, 0.0, 0.0]),
        "medial_L":  np.array([ 1.0, 0.0, 0.0]),
        "lateral_R": np.array([ 1.0, 0.0, 0.0]),
        "medial_R":  np.array([-1.0, 0.0, 0.0]),
    }
    vd = view_dirs[view]
    light = np.clip(np.einsum("ij,j->i", normals, vd), 0, 1)
    light = 0.4 + 0.6 * light  # ambient + diffuse

    # Map values to RGB via cmap
    cm = plt.get_cmap(cmap)
    norm_vals = np.clip((face_vals - vmin) / (vmax - vmin), 0, 1)
    rgba = cm(norm_vals)
    # Apply lighting (only to RGB)
    rgba[..., :3] *= light[:, None]
    # NaN faces -> gray
    nan_mask = np.isnan(face_vals)
    rgba[nan_mask] = [0.6, 0.6, 0.6, 1.0]

    poly = Poly3DCollection(coords[faces], facecolors=rgba, edgecolors="none", linewidths=0)
    ax.add_collection3d(poly)

    # Frame
    margin = 5
    mn = coords.min(axis=0) - margin
    mx = coords.max(axis=0) + margin
    ax.set_xlim(mn[0], mx[0])
    ax.set_ylim(mn[1], mx[1])
    ax.set_zlim(mn[2], mx[2])
    # Equal aspect
    ax.set_box_aspect((mx - mn))
    ax.set_axis_off()

    # Camera
    if view == "lateral_L":
        ax.view_init(elev=0, azim=180)
    elif view == "medial_L":
        ax.view_init(elev=0, azim=0)
    elif view == "lateral_R":
        ax.view_init(elev=0, azim=0)
    elif view == "medial_R":
        ax.view_init(elev=0, azim=180)


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    subject = sys.argv[1]
    out_dir = PROJECT_ROOT / "derivatives" / "myelin_map" / subject
    anat = out_dir / "anat"
    qc_dir = PROJECT_ROOT / "derivatives" / "qc" / subject
    qc_dir.mkdir(parents=True, exist_ok=True)

    # Use the smoothed map for visualization (HCP convention)
    L_myelin = load_gifti_metric(out_dir / "L.SmoothedMyelinMap.native.func.gii")
    R_myelin = load_gifti_metric(out_dir / "R.SmoothedMyelinMap.native.func.gii")
    L_mask = load_gifti_metric(anat / "L.cortex.shape.gii")
    R_mask = load_gifti_metric(anat / "R.cortex.shape.gii")
    L_coords, L_faces = load_gifti_surface(anat / "L.midthickness.surf.gii")
    R_coords, R_faces = load_gifti_surface(anat / "R.midthickness.surf.gii")

    # Combine all cortex values for shared range
    all_cortex = np.concatenate([L_myelin[L_mask > 0.5], R_myelin[R_mask > 0.5]])
    print(f"L cortex vertices: {int((L_mask > 0.5).sum())} / {len(L_mask)}")
    print(f"R cortex vertices: {int((R_mask > 0.5).sum())} / {len(R_mask)}")
    print(f"myelin range (cortex): min={all_cortex.min():.2f} max={all_cortex.max():.2f}")
    print(f"  4-96 percentile: {np.percentile(all_cortex, 4):.2f} - {np.percentile(all_cortex, 96):.2f}")

    vmin = float(np.percentile(all_cortex, 4))
    vmax = float(np.percentile(all_cortex, 96))

    # Figure 1: 4 surface views
    fig = plt.figure(figsize=(16, 10))
    panels = [
        ("lateral_L",  L_coords, L_faces, L_myelin, L_mask, "L lateral"),
        ("lateral_R",  R_coords, R_faces, R_myelin, R_mask, "R lateral"),
        ("medial_L",   L_coords, L_faces, L_myelin, L_mask, "L medial"),
        ("medial_R",   R_coords, R_faces, R_myelin, R_mask, "R medial"),
    ]
    for i, (view, c, f, v, m, title) in enumerate(panels):
        ax = fig.add_subplot(2, 2, i + 1, projection="3d")
        render_surface(ax, c, f, v, vmin, vmax, view, mask=m, cmap="hot")
        ax.set_title(title, fontsize=12)

    cax = fig.add_axes([0.92, 0.15, 0.015, 0.7])
    sm = plt.cm.ScalarMappable(cmap="hot", norm=plt.Normalize(vmin=vmin, vmax=vmax))
    sm.set_array([])
    cb = plt.colorbar(sm, cax=cax)
    cb.set_label("Smoothed myelin map (T1w/T2w)", fontsize=10)

    fig.suptitle(f"{subject} — Smoothed myelin map (FWHM 4mm), midthickness surface  "
                 f"[4–96 percentile {vmin:.2f}–{vmax:.2f}]", fontsize=13)
    fig.tight_layout(rect=[0, 0, 0.91, 0.97])
    out1 = qc_dir / f"{subject}_myelin_map_surface.png"
    fig.savefig(str(out1), dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out1}")

    # Figure 2: histogram
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(all_cortex, bins=80, color="steelblue", edgecolor="black", linewidth=0.3)
    ax.axvline(np.median(all_cortex), color="red", linestyle="--", label=f"median {np.median(all_cortex):.2f}")
    ax.set_xlabel("Smoothed myelin map (T1w/T2w)")
    ax.set_ylabel("# cortex vertices")
    ax.set_title(f"{subject} — myelin map distribution (cortex vertices only)")
    ax.legend()
    out2 = qc_dir / f"{subject}_myelin_map_histogram.png"
    fig.tight_layout()
    fig.savefig(str(out2), dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")

    # Figure 3: volume T1/T2 ribbon-masked, axial slices
    vol = nib.load(str(out_dir / "T1wDividedByT2w_ribbon.nii.gz")).get_fdata()
    nonzero = vol[vol > 0]
    vvmin, vvmax = float(np.percentile(nonzero, 4)), float(np.percentile(nonzero, 96))
    fig, axes = plt.subplots(2, 4, figsize=(16, 8))
    fracs = [0.30, 0.45, 0.55, 0.65, 0.75]
    for i, frac in enumerate(fracs[:4]):
        sl = np.rot90(np.take(vol, int(vol.shape[2] * frac), axis=2))
        axes[0, i].imshow(sl, cmap="hot", vmin=vvmin, vmax=vvmax)
        axes[0, i].set_title(f"axial @ {frac:.0%}")
        axes[0, i].axis("off")
    for i, frac in enumerate(fracs[:4]):
        sl = np.rot90(np.take(vol, int(vol.shape[1] * frac), axis=1))
        axes[1, i].imshow(sl, cmap="hot", vmin=vvmin, vmax=vvmax)
        axes[1, i].set_title(f"coronal @ {frac:.0%}")
        axes[1, i].axis("off")
    fig.suptitle(f"{subject} — T1/T2 (cortical ribbon, raw before surface mapping) "
                 f"[{vvmin:.2f}–{vvmax:.2f}]", fontsize=13)
    fig.tight_layout()
    out3 = qc_dir / f"{subject}_myelin_map_volume.png"
    fig.savefig(str(out3), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out3}")


if __name__ == "__main__":
    main()
