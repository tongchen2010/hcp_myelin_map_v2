"""QC for step 01: T2-to-T1 registration + bias field.

Two figures:
  1. T1 (gray) with T2_to_T1 (red overlay edges) — verify rigid alignment
  2. Bias field colormap — should be smooth, low spatial frequency

Usage:
    python qc_step01.py <subject_id>
"""
import sys
import os
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import sobel

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))


def slice_at_frac(data, axis, frac):
    idx = int(round(data.shape[axis] * frac))
    return np.rot90(np.take(data, idx, axis=axis))


def edges(img2d):
    """Sobel edge magnitude."""
    gx = sobel(img2d, axis=0)
    gy = sobel(img2d, axis=1)
    return np.hypot(gx, gy)


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    subject = sys.argv[1]
    preproc = PROJECT_ROOT / "derivatives" / "myelin_map" / subject / "preproc"
    qc_dir = PROJECT_ROOT / "derivatives" / "qc" / subject
    qc_dir.mkdir(parents=True, exist_ok=True)

    t1 = nib.load(str(preproc / "T1.nii.gz")).get_fdata()
    t2 = nib.load(str(preproc / "T2_to_T1.nii.gz")).get_fdata()
    bias = nib.load(str(preproc / "bias_field.nii.gz")).get_fdata()

    # Figure 1: T1 (gray) with T2 edges overlaid red, multi-slice
    fracs = [0.30, 0.45, 0.55, 0.70]
    views = [(2, "axial"), (1, "coronal"), (0, "sagittal")]

    fig, axes = plt.subplots(len(views), len(fracs), figsize=(4 * len(fracs), 4 * len(views)))
    for r, (axis, vname) in enumerate(views):
        for c, frac in enumerate(fracs):
            t1_s = slice_at_frac(t1, axis, frac)
            t2_s = slice_at_frac(t2, axis, frac)
            t2_edges = edges(t2_s)
            t2_edges_norm = t2_edges / (np.percentile(t2_edges[t2_edges > 0], 95) + 1e-6)
            t2_edges_norm = np.clip(t2_edges_norm, 0, 1)

            # base T1 in gray, scaled to 99th percentile
            vmax_t1 = np.percentile(t1_s[t1_s > 0], 99) if (t1_s > 0).any() else 1
            ax = axes[r, c]
            ax.imshow(t1_s, cmap="gray", vmin=0, vmax=vmax_t1)
            # overlay T2 edges in red, alpha = edge magnitude
            rgba = np.zeros(t1_s.shape + (4,), dtype=float)
            rgba[..., 0] = 1.0  # R
            rgba[..., 3] = t2_edges_norm * 0.7  # alpha
            ax.imshow(rgba)
            ax.set_title(f"{vname} @ {frac:.0%}", fontsize=11)
            ax.axis("off")

    fig.suptitle(f"{subject} — T1 (gray) + T2_to_T1 edges (red): rigid alignment QC",
                 fontsize=14, y=0.995)
    fig.tight_layout()
    out1 = qc_dir / f"{subject}_step01_T2_to_T1_alignment.png"
    fig.savefig(str(out1), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out1}")

    # Figure 2: bias field
    fig, axes = plt.subplots(len(views), len(fracs), figsize=(4 * len(fracs), 4 * len(views)))
    bias_in_brain = bias[bias > 0]
    vmin, vmax = np.percentile(bias_in_brain, 2), np.percentile(bias_in_brain, 98)
    for r, (axis, vname) in enumerate(views):
        for c, frac in enumerate(fracs):
            b_s = slice_at_frac(bias, axis, frac)
            ax = axes[r, c]
            im = ax.imshow(b_s, cmap="viridis", vmin=vmin, vmax=vmax)
            ax.set_title(f"{vname} @ {frac:.0%}", fontsize=11)
            ax.axis("off")
    fig.suptitle(f"{subject} — bias field (sqrt(T1·T2), smoothed, normalized) "
                 f"range [{vmin:.2f}, {vmax:.2f}]", fontsize=14, y=0.995)
    fig.tight_layout()
    out2 = qc_dir / f"{subject}_step01_bias_field.png"
    fig.savefig(str(out2), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")


if __name__ == "__main__":
    main()
