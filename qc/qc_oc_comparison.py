"""Compare myelin map before vs after Glasser 2011 surface outlier correction.

Side-by-side surface views + histograms.

Usage:
    python qc_oc_comparison.py <subject_id>
"""
import sys
import os
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))


def load_metric(p):
    return nib.load(str(p)).darrays[0].data


def load_surface(p):
    g = nib.load(str(p))
    return g.darrays[0].data, g.darrays[1].data


def render_surface(ax, coords, faces, values, vmin, vmax, view, mask=None, cmap="hot"):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    v = values.astype(float).copy()
    if mask is not None:
        v[mask < 0.5] = np.nan
    face_vals = np.nanmean(v[faces], axis=1)

    v0, v1, v2 = coords[faces[:, 0]], coords[faces[:, 1]], coords[faces[:, 2]]
    normals = np.cross(v1 - v0, v2 - v0)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-9

    view_dirs = {
        "lateral_L": np.array([-1.0, 0.0, 0.0]),
        "lateral_R": np.array([ 1.0, 0.0, 0.0]),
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
    subj_dir = PROJECT_ROOT / "derivatives" / "myelin_map" / subject
    anat = subj_dir / "anat"
    qc_dir = PROJECT_ROOT / "derivatives" / "qc" / subject

    fig = plt.figure(figsize=(16, 12))

    for col, HEMI in enumerate(["L", "R"]):
        coords, faces = load_surface(anat / f"{HEMI}.midthickness.surf.gii")
        mask = load_metric(anat / f"{HEMI}.cortex.shape.gii")
        before = load_metric(subj_dir / f"{HEMI}.SmoothedMyelinMap.native.func.gii")
        after = load_metric(subj_dir / f"{HEMI}.SmoothedMyelinMap_OC.native.func.gii")

        cortex_mask = mask > 0.5
        # Same vmin/vmax for both for fair comparison
        all_vals = np.concatenate([before[cortex_mask], after[cortex_mask]])
        vmin, vmax = float(np.percentile(all_vals, 4)), float(np.percentile(all_vals, 96))

        ax_b = fig.add_subplot(2, 2, col + 1, projection="3d")
        render_surface(ax_b, coords, faces, before, vmin, vmax, f"lateral_{HEMI}", mask=mask)
        ax_b.set_title(f"{HEMI} BEFORE OC  max={before[cortex_mask].max():.2f}", fontsize=11)

        ax_a = fig.add_subplot(2, 2, 3 + col, projection="3d")
        render_surface(ax_a, coords, faces, after, vmin, vmax, f"lateral_{HEMI}", mask=mask)
        ax_a.set_title(f"{HEMI} AFTER OC   max={after[cortex_mask].max():.2f}", fontsize=11)

    fig.suptitle(f"{subject} — Glasser 2011 surface outlier correction (2 SD vs 10-step neighborhood)",
                 fontsize=13)
    fig.tight_layout()
    out = qc_dir / f"{subject}_outlier_correction_comparison.png"
    fig.savefig(str(out), dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out}")

    # Histogram comparison
    fig, axes = plt.subplots(1, 2, figsize=(14, 4))
    for ax, HEMI in zip(axes, ["L", "R"]):
        mask = load_metric(anat / f"{HEMI}.cortex.shape.gii") > 0.5
        before = load_metric(subj_dir / f"{HEMI}.SmoothedMyelinMap.native.func.gii")[mask]
        after = load_metric(subj_dir / f"{HEMI}.SmoothedMyelinMap_OC.native.func.gii")[mask]

        bins = np.linspace(0, np.percentile(np.concatenate([before, after]), 99.5), 80)
        ax.hist(before, bins=bins, alpha=0.5, color="red", label=f"before  max={before.max():.2f}")
        ax.hist(after, bins=bins, alpha=0.5, color="blue", label=f"after   max={after.max():.2f}")
        ax.set_xlabel("Smoothed myelin (T1w/T2w)")
        ax.set_ylabel("# cortex vertices")
        ax.set_title(f"{HEMI} hemisphere")
        ax.legend()
    fig.suptitle(f"{subject} — outlier correction effect on distribution (zoomed to 99.5%ile)")
    fig.tight_layout()
    out2 = qc_dir / f"{subject}_outlier_correction_histogram.png"
    fig.savefig(str(out2), dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")


if __name__ == "__main__":
    main()
