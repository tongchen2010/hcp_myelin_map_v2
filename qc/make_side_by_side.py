"""Side-by-side T1 vs T2 QC at matched anatomical fractional levels.

Usage:
    python make_side_by_side.py <subject_id>
    python make_side_by_side.py 26799_2
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt

from _paths import find_t1_t2, qc_dir


def slice_at_frac(data, axis, frac):
    idx = int(round(data.shape[axis] * frac))
    return np.rot90(np.take(data, idx, axis=axis))


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    subject = sys.argv[1]

    t1_path, t2_path = find_t1_t2(subject)
    out_dir = qc_dir(subject)

    t1_img = nib.load(str(t1_path))
    t2_img = nib.load(str(t2_path))
    t1 = t1_img.get_fdata()
    t2 = t2_img.get_fdata()
    t1_z = tuple(round(z, 2) for z in t1_img.header.get_zooms()[:3])
    t2_z = tuple(round(z, 2) for z in t2_img.header.get_zooms()[:3])

    fracs = [0.30, 0.45, 0.55, 0.65, 0.75]
    views = [(2, "axial"), (1, "coronal"), (0, "sagittal")]

    fig, axes = plt.subplots(len(views) * 2, len(fracs), figsize=(4 * len(fracs), 4 * len(views) * 2))

    for v, (axis, vname) in enumerate(views):
        for c, frac in enumerate(fracs):
            t1_slice = slice_at_frac(t1, axis, frac)
            t2_slice = slice_at_frac(t2, axis, frac)
            vmax_t1 = np.percentile(t1_slice[t1_slice > 0], 99) if (t1_slice > 0).any() else 1
            vmax_t2 = np.percentile(t2_slice[t2_slice > 0], 99) if (t2_slice > 0).any() else 1
            axes[v * 2, c].imshow(t1_slice, cmap="gray", vmin=0, vmax=vmax_t1)
            axes[v * 2 + 1, c].imshow(t2_slice, cmap="gray", vmin=0, vmax=vmax_t2)
            axes[v * 2, c].set_title(f"T1 {vname} @ {frac:.0%}")
            axes[v * 2 + 1, c].set_title(f"T2 {vname} @ {frac:.0%}")
            axes[v * 2, c].axis("off")
            axes[v * 2 + 1, c].axis("off")

    fig.suptitle(f"{subject} — T1 {t1_z} mm  vs  T2 {t2_z} mm", fontsize=16, y=0.995)
    fig.tight_layout()
    out = out_dir / f"{subject}_T1_vs_T2_side_by_side.png"
    fig.savefig(str(out), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out}")


if __name__ == "__main__":
    main()
