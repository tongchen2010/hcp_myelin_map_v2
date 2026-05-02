"""Visualize the difference between MI-based and BBR-based T2-to-T1 registration.

Compares:
  preproc/_backup_MI/T2_to_T1.nii.gz   (Glasser 2011 paper's flirt 6-DOF MI)
  preproc/T2_to_T1.nii.gz              (HCP-style epi_reg BBR)

Three figures:
  1. Side-by-side T1 anatomy with each T2's edges overlaid (red MI / cyan BBR)
  2. Difference map (T2_BBR - T2_MI) — voxel-level intensity differences
  3. Zoom into a few representative slices showing both alignments together

Usage:
    python qc_registration_comparison.py <subject_id>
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
    gx = sobel(img2d, axis=0)
    gy = sobel(img2d, axis=1)
    return np.hypot(gx, gy)


def normalize_edges(e):
    nz = e[e > 0]
    if nz.size == 0:
        return e
    return np.clip(e / (np.percentile(nz, 95) + 1e-6), 0, 1)


def main():
    if len(sys.argv) != 2:
        print(__doc__); sys.exit(1)
    subject = sys.argv[1]
    preproc = PROJECT_ROOT / "derivatives" / "myelin_map" / subject / "preproc"
    backup = preproc / "_backup_MI"
    qc_dir = PROJECT_ROOT / "derivatives" / "qc" / subject
    qc_dir.mkdir(parents=True, exist_ok=True)

    if not (preproc / "T2_to_T1.nii.gz").exists():
        print(f"ERROR: BBR T2_to_T1 not found at {preproc}", file=sys.stderr)
        sys.exit(1)
    if not (backup / "T2_to_T1.nii.gz").exists():
        print(f"ERROR: MI backup T2_to_T1 not found at {backup}", file=sys.stderr)
        sys.exit(1)

    t1 = nib.load(str(preproc / "T1.nii.gz")).get_fdata()
    t2_mi = nib.load(str(backup / "T2_to_T1.nii.gz")).get_fdata()
    t2_bbr = nib.load(str(preproc / "T2_to_T1.nii.gz")).get_fdata()
    wmseg = nib.load(str(preproc / "T1_wmseg.nii.gz")).get_fdata()

    fracs_per_view = {"axial": [0.30, 0.45, 0.55, 0.70], "coronal": [0.30, 0.45, 0.55, 0.70]}
    views = [(2, "axial"), (1, "coronal")]

    # === Figure 1: side-by-side MI vs BBR alignment, edges over T1 ===
    fig = plt.figure(figsize=(20, 10))
    n_cols = 4  # 4 fracs
    n_rows = 4  # MI axial / BBR axial / MI coronal / BBR coronal

    row = 0
    for axis, vname in views:
        for which, t2, color_rgb in [("MI",  t2_mi,  (1.0, 0.2, 0.2)),
                                      ("BBR", t2_bbr, (0.2, 1.0, 1.0))]:
            for c, frac in enumerate(fracs_per_view[vname]):
                ax = fig.add_subplot(n_rows, n_cols, row * n_cols + c + 1)
                t1_s = slice_at_frac(t1, axis, frac)
                t2_s = slice_at_frac(t2, axis, frac)
                t2_e = normalize_edges(edges(t2_s))

                vmax = np.percentile(t1_s[t1_s > 0], 99) if (t1_s > 0).any() else 1
                ax.imshow(t1_s, cmap="gray", vmin=0, vmax=vmax)

                rgba = np.zeros(t1_s.shape + (4,), dtype=float)
                rgba[..., 0] = color_rgb[0]
                rgba[..., 1] = color_rgb[1]
                rgba[..., 2] = color_rgb[2]
                rgba[..., 3] = t2_e * 0.7
                ax.imshow(rgba)
                ax.set_title(f"{which} — {vname} @ {frac:.0%}", fontsize=10)
                ax.axis("off")
            row += 1

    fig.suptitle(f"{subject} — T2→T1 alignment: T1 (gray) + T2 edges (RED=MI Glasser2011 / CYAN=BBR HCP)",
                 fontsize=13)
    fig.tight_layout()
    out1 = qc_dir / f"{subject}_registration_MI_vs_BBR.png"
    fig.savefig(str(out1), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out1}")

    # === Figure 2: difference map ===
    diff = (t2_bbr - t2_mi).astype(np.float32)

    fig = plt.figure(figsize=(20, 6))
    n_cols = 4
    pct_range = float(np.percentile(np.abs(diff[diff != 0]), 95)) if (diff != 0).any() else 1.0
    for c, frac in enumerate(fracs_per_view["axial"]):
        ax = fig.add_subplot(2, n_cols, c + 1)
        d = slice_at_frac(diff, 2, frac)
        ax.imshow(d, cmap="RdBu_r", vmin=-pct_range, vmax=pct_range)
        ax.set_title(f"axial @ {frac:.0%}", fontsize=10)
        ax.axis("off")
    for c, frac in enumerate(fracs_per_view["coronal"]):
        ax = fig.add_subplot(2, n_cols, n_cols + c + 1)
        d = slice_at_frac(diff, 1, frac)
        ax.imshow(d, cmap="RdBu_r", vmin=-pct_range, vmax=pct_range)
        ax.set_title(f"coronal @ {frac:.0%}", fontsize=10)
        ax.axis("off")

    fig.suptitle(f"{subject} — T2_BBR − T2_MI (intensity difference, ±{pct_range:.1f}). "
                 f"Red=BBR brighter, Blue=MI brighter. Where they're equal → black.",
                 fontsize=13)
    fig.tight_layout()
    out2 = qc_dir / f"{subject}_registration_BBR_minus_MI.png"
    fig.savefig(str(out2), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")

    # === Figure 3: both alignments together with WM seg boundary highlighted ===
    fig = plt.figure(figsize=(20, 5))
    fracs = [0.35, 0.50, 0.60, 0.70]
    for c, frac in enumerate(fracs):
        ax = fig.add_subplot(1, len(fracs), c + 1)
        t1_s = slice_at_frac(t1, 2, frac)
        wm_s = slice_at_frac(wmseg, 2, frac)
        t2_mi_e = normalize_edges(edges(slice_at_frac(t2_mi, 2, frac)))
        t2_bbr_e = normalize_edges(edges(slice_at_frac(t2_bbr, 2, frac)))

        vmax = np.percentile(t1_s[t1_s > 0], 99) if (t1_s > 0).any() else 1
        ax.imshow(t1_s, cmap="gray", vmin=0, vmax=vmax)

        # WM boundary (yellow) — the BBR target
        wm_edge = normalize_edges(edges(wm_s.astype(float)))
        rgba_w = np.zeros(t1_s.shape + (4,), dtype=float)
        rgba_w[..., 0] = 1.0; rgba_w[..., 1] = 1.0
        rgba_w[..., 3] = wm_edge * 0.9
        ax.imshow(rgba_w)

        # MI edges in red
        rgba_mi = np.zeros(t1_s.shape + (4,), dtype=float)
        rgba_mi[..., 0] = 1.0
        rgba_mi[..., 3] = t2_mi_e * 0.5
        ax.imshow(rgba_mi)

        # BBR edges in cyan
        rgba_bbr = np.zeros(t1_s.shape + (4,), dtype=float)
        rgba_bbr[..., 1] = 1.0; rgba_bbr[..., 2] = 1.0
        rgba_bbr[..., 3] = t2_bbr_e * 0.5
        ax.imshow(rgba_bbr)

        ax.set_title(f"axial @ {frac:.0%}", fontsize=10)
        ax.axis("off")

    fig.suptitle(f"{subject} — T1 (gray) + WM boundary (YELLOW = BBR target) + T2_MI (red) + T2_BBR (cyan)",
                 fontsize=13)
    fig.tight_layout()
    out3 = qc_dir / f"{subject}_registration_BBR_target_overlay.png"
    fig.savefig(str(out3), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out3}")

    # Print numerical comparison
    diff_in_brain = diff[(t1 > 0)]
    print(f"\nNumerical comparison (within T1>0 mask):")
    print(f"  N voxels:       {diff_in_brain.size}")
    print(f"  mean |diff|:    {np.mean(np.abs(diff_in_brain)):.3f}")
    print(f"  median |diff|:  {np.median(np.abs(diff_in_brain)):.3f}")
    print(f"  max |diff|:     {np.max(np.abs(diff_in_brain)):.3f}")
    print(f"  % voxels |diff| > 1% of T2 mean: "
          f"{100 * np.mean(np.abs(diff_in_brain) > 0.01 * t2_mi[t1 > 0].mean()):.1f}%")


if __name__ == "__main__":
    main()
