"""Three-way comparison of T2-to-T1 registration methods on the same subject.

Compares:
  1. MI       — Glasser 2011 paper method: flirt 6-DOF -cost normmi
  2. FS-BBR   — FreeSurfer internal bbregister (via T2.prenorm.mgz reslice)
  3. FSL-BBR  — HCP literal: epi_reg flirt-bbr with FS WM seg

Required input layout:
  preproc/_backup_MI/T2_to_T1.{nii.gz,mat,...}
  preproc/_backup_BBRsimple/T2_to_T1.{nii.gz,mat,...}
  preproc/T2_to_T1.{nii.gz,mat,...}                 (current = FSL-BBR after step 01c)

Outputs (under derivatives/qc/<subject>/):
  three_way_alignment.png      — T1 + T2 edges per method (red/cyan/yellow)
  three_way_diff_pairs.png     — pairwise intensity difference maps
  three_way_T2_in_ribbon.png   — T2 distribution in cortical ribbon per method
  three_way_summary.txt        — numerical summary

Usage:
    python qc_three_way_registration.py <subject_id>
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
    anat = PROJECT_ROOT / "derivatives" / "myelin_map" / subject / "anat"
    qc_dir = PROJECT_ROOT / "derivatives" / "qc" / subject
    qc_dir.mkdir(parents=True, exist_ok=True)

    methods = {
        "MI":      {"path": preproc / "_backup_MI"        / "T2_to_T1.nii.gz",
                    "color": (1.0, 0.2, 0.2)},  # red
        "FS-BBR":  {"path": preproc / "_backup_BBRsimple" / "T2_to_T1.nii.gz",
                    "color": (0.2, 1.0, 1.0)},  # cyan
        "FSL-BBR": {"path": preproc                       / "T2_to_T1.nii.gz",
                    "color": (1.0, 1.0, 0.2)},  # yellow
    }

    # Sanity check: all three files must exist
    for name, info in methods.items():
        if not info["path"].exists():
            print(f"ERROR: {name} file not found: {info['path']}", file=sys.stderr)
            sys.exit(1)
        info["data"] = nib.load(str(info["path"])).get_fdata()
        print(f"  {name:8s}: shape={info['data'].shape}, "
              f"range=[{info['data'].min():.0f}, {info['data'].max():.0f}], "
              f"mean={info['data'].mean():.1f}")

    t1 = nib.load(str(preproc / "T1.nii.gz")).get_fdata()
    ribbon = nib.load(str(anat / "ribbon.nii.gz")).get_fdata()

    # =========================================================================
    # Figure 1: T1 + 3 colored T2 edge overlays (alignment QC)
    # =========================================================================
    fracs = [0.30, 0.45, 0.55, 0.70]
    fig, axes = plt.subplots(3, 4, figsize=(28, 22))
    for r, (name, info) in enumerate(methods.items()):
        for c, frac in enumerate(fracs):
            ax = axes[r, c]
            t1_s = slice_at_frac(t1, 2, frac)  # axial
            t2_s = slice_at_frac(info["data"], 2, frac)
            t2_e = normalize_edges(edges(t2_s))

            vmax = np.percentile(t1_s[t1_s > 0], 99) if (t1_s > 0).any() else 1
            ax.imshow(t1_s, cmap="gray", vmin=0, vmax=vmax)
            rgba = np.zeros(t1_s.shape + (4,), dtype=float)
            rgba[..., 0] = info["color"][0]
            rgba[..., 1] = info["color"][1]
            rgba[..., 2] = info["color"][2]
            rgba[..., 3] = t2_e * 0.7
            ax.imshow(rgba)
            ax.set_title(f"{name} — axial @ {frac:.0%}", fontsize=10)
            ax.axis("off")
    fig.suptitle(f"{subject} — T1 (gray) + T2 edges per method "
                 f"(MI=red, FS-BBR=cyan, FSL-BBR=yellow)", fontsize=18)
    fig.tight_layout()
    out1 = qc_dir / f"{subject}_three_way_alignment.png"
    fig.savefig(str(out1), dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out1}")

    # =========================================================================
    # Figure 2: pairwise difference maps (which methods disagree where)
    # =========================================================================
    pairs = [("FS-BBR", "MI"), ("FSL-BBR", "MI"), ("FSL-BBR", "FS-BBR")]
    fig, axes = plt.subplots(len(pairs), len(fracs), figsize=(28, 18))
    for r, (a_name, b_name) in enumerate(pairs):
        a, b = methods[a_name]["data"], methods[b_name]["data"]
        diff = (a - b).astype(np.float32)
        pct_range = float(np.percentile(np.abs(diff[t1 > 0]), 95)) if (t1 > 0).any() else 1.0
        for c, frac in enumerate(fracs):
            ax = axes[r, c]
            d = slice_at_frac(diff, 2, frac)
            ax.imshow(d, cmap="RdBu_r", vmin=-pct_range, vmax=pct_range)
            ax.set_title(f"{a_name} − {b_name}, axial @ {frac:.0%}", fontsize=10)
            ax.axis("off")
    fig.suptitle(f"{subject} — pairwise T2 intensity diffs (red = first method brighter)",
                 fontsize=18)
    fig.tight_layout()
    out2 = qc_dir / f"{subject}_three_way_diff_pairs.png"
    fig.savefig(str(out2), dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out2}")

    # =========================================================================
    # Figure 3: T2 distribution in cortical ribbon
    # =========================================================================
    ribbon_mask = (ribbon == 3) | (ribbon == 42)  # cortical GM
    fig, ax = plt.subplots(figsize=(14, 7))
    for name, info in methods.items():
        vals_in_ribbon = info["data"][ribbon_mask]
        # Clip view to 99th percentile for readability
        bins = np.linspace(0, np.percentile(vals_in_ribbon[vals_in_ribbon > 0], 99.5), 80)
        ax.hist(vals_in_ribbon, bins=bins, histtype="step", linewidth=2,
                label=f"{name}: T2<5 count={int((vals_in_ribbon < 5).sum())}, "
                      f"median={np.median(vals_in_ribbon):.0f}",
                color=info["color"][:3])
    ax.set_xlabel("T2 intensity (in cortical ribbon)", fontsize=13)
    ax.set_ylabel("# voxels", fontsize=13)
    ax.set_title(f"{subject} — T2 distribution in cortical ribbon, per method", fontsize=14)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    out3 = qc_dir / f"{subject}_three_way_T2_in_ribbon.png"
    fig.savefig(str(out3), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out3}")

    # =========================================================================
    # Numerical summary text
    # =========================================================================
    summary_lines = [f"Three-way registration comparison for {subject}", "=" * 60, ""]
    for name, info in methods.items():
        d = info["data"]
        in_rib = d[ribbon_mask]
        nz_in_rib = in_rib[in_rib > 0]
        summary_lines.append(f"{name}:")
        summary_lines.append(f"  whole-image: min={d.min():.1f} max={d.max():.1f} mean={d.mean():.1f}")
        summary_lines.append(f"  in ribbon  : N={len(in_rib)}  T2<5 count={int((in_rib<5).sum())}  "
                             f"median={np.median(in_rib):.1f}  P1={np.percentile(nz_in_rib,1):.1f}  "
                             f"P99={np.percentile(nz_in_rib,99):.1f}")
        summary_lines.append("")

    # Pairwise diff stats
    summary_lines.append("Pairwise intensity differences (within T1>0):")
    for a_name, b_name in pairs:
        a, b = methods[a_name]["data"], methods[b_name]["data"]
        diff = (a - b)[t1 > 0]
        summary_lines.append(f"  {a_name} − {b_name}: mean|diff|={np.mean(np.abs(diff)):.2f}  "
                             f"median|diff|={np.median(np.abs(diff)):.2f}  "
                             f"max|diff|={np.max(np.abs(diff)):.0f}")
    summary_lines.append("")

    # Matrices
    summary_lines.append("Transformation matrices (raw T2 → T1 working space):")
    for name in methods:
        path = methods[name]["path"].parent / "T2_to_T1.mat"
        if path.exists():
            with open(path) as f:
                summary_lines.append(f"  {name}:")
                summary_lines.append("    " + f.read().strip().replace("\n", "\n    "))
                summary_lines.append("")

    summary_path = qc_dir / f"{subject}_three_way_summary.txt"
    summary_path.write_text("\n".join(summary_lines))
    print(f"saved -> {summary_path}")
    print()
    print("=" * 60)
    print("\n".join(summary_lines))


if __name__ == "__main__":
    main()
