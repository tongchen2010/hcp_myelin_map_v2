"""Compare 4-interp vs 1-interp T2 sharpness and myelin map values.

4-interp = default 02b_extract_fs_bbr_t2.sh (4 sequential interpolations)
1-interp = 02b_optimal_onestep.sh (HCP-style concat + single applywarp)

Backup of 4-interp results in preproc/_backup_BBRsimple_4interp/.
Current preproc/ + main myelin func.gii files = 1-interp results.

Outputs:
  qc/<subject>_interp_T2_sharpness.png       T2 axial slice side-by-side
  qc/<subject>_interp_myelin_histogram.png   Cortex MyelinMap distribution
  qc/<subject>_interp_difference.png         Voxel-level T2 difference

Usage:
    python qc_interp_comparison.py <subject>
"""
import sys
import os
from pathlib import Path

import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))


def slice_at_frac(data, axis, frac):
    idx = int(round(data.shape[axis] * frac))
    return np.rot90(np.take(data, idx, axis=axis))


def main():
    if len(sys.argv) != 2:
        print(__doc__); sys.exit(1)
    subj = sys.argv[1]
    sub_dir = PROJECT_ROOT / "derivatives" / "myelin_map" / subj
    preproc = sub_dir / "preproc"
    backup4 = preproc / "_backup_BBRsimple_4interp"
    qc = PROJECT_ROOT / "derivatives" / "qc" / subj
    qc.mkdir(parents=True, exist_ok=True)

    t2_4 = nib.load(str(backup4 / "T2_to_T1.nii.gz")).get_fdata()
    t2_1 = nib.load(str(preproc / "T2_to_T1.nii.gz")).get_fdata()
    t1   = nib.load(str(preproc / "T1.nii.gz")).get_fdata()

    print(f"4-interp T2: range=[{t2_4.min():.0f}, {t2_4.max():.0f}], mean={t2_4.mean():.1f}")
    print(f"1-interp T2: range=[{t2_1.min():.0f}, {t2_1.max():.0f}], mean={t2_1.mean():.1f}")

    # ===== Figure 1: T2 sharpness side by side =====
    fracs = [0.40, 0.50, 0.60, 0.70]
    fig, axes = plt.subplots(2, len(fracs), figsize=(5 * len(fracs), 10))
    for c, frac in enumerate(fracs):
        for r, (label, data) in enumerate([("4-interp (default)", t2_4),
                                            ("1-interp (HCP one-step)", t2_1)]):
            ax = axes[r, c]
            sl = slice_at_frac(data, 2, frac)
            vmax = np.percentile(sl[sl > 0], 99) if (sl > 0).any() else 1
            ax.imshow(sl, cmap="gray", vmin=0, vmax=vmax)
            ax.set_title(f"{label} — axial @ {frac:.0%}", fontsize=11)
            ax.axis("off")
    fig.suptitle(f"{subj} — T2 in T1 grid: 4-interp vs 1-interp (HCP)",
                 fontsize=14, y=0.995)
    fig.tight_layout()
    out1 = qc / f"{subj}_interp_T2_sharpness.png"
    fig.savefig(str(out1), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out1}")

    # ===== Figure 2: difference map (T2_1 - T2_4) =====
    diff = (t2_1 - t2_4).astype(np.float32)
    in_brain = diff[t1 > 0]
    p95 = float(np.percentile(np.abs(in_brain), 95))

    fig, axes = plt.subplots(1, len(fracs), figsize=(5 * len(fracs), 5))
    for c, frac in enumerate(fracs):
        ax = axes[c]
        d = slice_at_frac(diff, 2, frac)
        ax.imshow(d, cmap="RdBu_r", vmin=-p95, vmax=p95)
        ax.set_title(f"axial @ {frac:.0%}", fontsize=11)
        ax.axis("off")
    fig.suptitle(f"{subj} — T2 intensity difference: 1-interp − 4-interp "
                 f"(red=1-interp brighter, ±{p95:.1f}). Edges = sharper preserved.",
                 fontsize=13, y=1.05)
    fig.tight_layout()
    out2 = qc / f"{subj}_interp_difference.png"
    fig.savefig(str(out2), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")

    print(f"  T2 diff stats (in T1>0 brain):")
    print(f"    mean |diff|   = {np.mean(np.abs(in_brain)):.2f}")
    print(f"    median |diff| = {np.median(np.abs(in_brain)):.2f}")
    print(f"    max |diff|    = {np.max(np.abs(in_brain)):.0f}")

    # ===== Figure 3: MyelinMap histogram comparison =====
    # 4-interp myelin maps in backup4/myelin/, 1-interp in main dir
    bk_myelin = backup4 / "myelin"
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for c, HEMI in enumerate(["L", "R"]):
        cortex_mask = nib.load(str(sub_dir / "anat" / f"{HEMI}.cortex.shape.gii")).darrays[0].data > 0.5
        v_4 = nib.load(str(bk_myelin / f"{HEMI}.MyelinMap_BC_refMean.native.func.gii")).darrays[0].data[cortex_mask]
        v_1 = nib.load(str(sub_dir / f"{HEMI}.MyelinMap_BC_refMean.native.func.gii")).darrays[0].data[cortex_mask]

        bins = np.linspace(min(v_4.min(), v_1.min()),
                           max(v_4.max(), v_1.max()), 80)
        ax = axes[c]
        ax.hist(v_4, bins=bins, histtype="step", linewidth=2, color="C0",
                label=f"4-interp (default)\nmean={v_4.mean():.2f}, max={v_4.max():.2f}")
        ax.hist(v_1, bins=bins, histtype="step", linewidth=2, color="C3",
                label=f"1-interp (HCP)\nmean={v_1.mean():.2f}, max={v_1.max():.2f}")
        ax.set_xlabel("Smoothed MyelinMap_BC_refMean (T1w/T2w)")
        ax.set_ylabel("# cortex vertices")
        ax.set_title(f"{HEMI} hemisphere")
        ax.legend(fontsize=10)

    fig.suptitle(f"{subj} — MyelinMap histogram: 4-interp vs 1-interp", fontsize=13)
    fig.tight_layout()
    out3 = qc / f"{subj}_interp_myelin_histogram.png"
    fig.savefig(str(out3), dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out3}")


if __name__ == "__main__":
    main()
