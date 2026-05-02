"""Shared path helpers for the myelin_map project."""
import os
from pathlib import Path


PROJECT_ROOT = Path(os.environ.get("MYELIN_PROJECT_ROOT", "/media/tong/hdd_2/data/myelin_map"))
RAWDATA = PROJECT_ROOT / "rawdata"
DERIVATIVES = PROJECT_ROOT / "derivatives"


def find_t1_t2(subject: str) -> tuple[Path, Path]:
    """Locate the T1w MPRAGE and T2w (SPACE or HASTE) NIfTI files for a subject.

    Convention: rawdata/<subject>/*MPRAGE*.nii.gz and rawdata/<subject>/*t2*.nii.gz
    """
    subj_dir = RAWDATA / subject
    if not subj_dir.is_dir():
        raise FileNotFoundError(f"No rawdata dir at {subj_dir}")

    t1_candidates = sorted(subj_dir.glob("*MPRAGE*.nii.gz"))
    t2_candidates = sorted(subj_dir.glob("*t2*.nii.gz"))
    if not t1_candidates:
        raise FileNotFoundError(f"No *MPRAGE*.nii.gz in {subj_dir}")
    if not t2_candidates:
        raise FileNotFoundError(f"No *t2*.nii.gz in {subj_dir}")
    if len(t1_candidates) > 1:
        raise RuntimeError(f"Multiple T1 candidates in {subj_dir}: {t1_candidates}")
    if len(t2_candidates) > 1:
        raise RuntimeError(f"Multiple T2 candidates in {subj_dir}: {t2_candidates}")
    return t1_candidates[0], t2_candidates[0]


def qc_dir(subject: str) -> Path:
    out = DERIVATIVES / "qc" / subject
    out.mkdir(parents=True, exist_ok=True)
    return out
