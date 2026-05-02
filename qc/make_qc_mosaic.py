"""3 orthogonal mosaics (axial / coronal / sagittal), 9 slices each, for T1 and T2.

Usage:
    python make_qc_mosaic.py <subject_id>
    python make_qc_mosaic.py 26799_2
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt

from _paths import find_t1_t2, qc_dir


def make_mosaic(img_data, axis: int, n: int = 9):
    """Pick n evenly spaced slices along `axis`, return concatenated 3x3 grid."""
    size = img_data.shape[axis]
    idx = np.linspace(int(size * 0.15), int(size * 0.85), n).astype(int)
    slices = [np.rot90(np.take(img_data, i, axis=axis)) for i in idx]
    h, w = slices[0].shape
    rows, cols = 3, 3
    grid = np.zeros((rows * h, cols * w), dtype=slices[0].dtype)
    for k, s in enumerate(slices):
        r, c = divmod(k, cols)
        grid[r * h:(r + 1) * h, c * w:(c + 1) * w] = s
    return grid


def render(nifti_path: Path, out_path: Path, title: str):
    img = nib.load(str(nifti_path))
    data = img.get_fdata()
    zooms = tuple(round(z, 2) for z in img.header.get_zooms()[:3])
    print(f"{title}: shape={data.shape}, voxel={zooms} mm")

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    for ax, axis, name in zip(axes, (2, 1, 0), ("axial", "coronal", "sagittal")):
        m = make_mosaic(data, axis)
        vmax = np.percentile(m[m > 0], 99) if (m > 0).any() else m.max()
        ax.imshow(m, cmap="gray", vmin=0, vmax=vmax)
        ax.set_title(f"{name} (n=9)")
        ax.axis("off")
    fig.suptitle(f"{title}\nshape={data.shape}  voxel={zooms} mm", fontsize=14)
    fig.tight_layout()
    fig.savefig(str(out_path), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"  -> {out_path}")


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    subject = sys.argv[1]

    t1, t2 = find_t1_t2(subject)
    out_dir = qc_dir(subject)

    render(t1, out_dir / f"{subject}_T1_mosaic.png", f"{subject} T1w ({t1.name})")
    render(t2, out_dir / f"{subject}_T2_mosaic.png", f"{subject} T2w ({t2.name})")


if __name__ == "__main__":
    main()
