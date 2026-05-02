#!/bin/bash
# Master pipeline: run every step end-to-end for one subject.
#
# Prerequisites:
#   * FreeSurfer 8.2 at /usr/local/freesurfer/8.2.0/, license.txt installed
#   * FSL 6.0+ on PATH
#   * Connectome Workbench (wb_command) on PATH
#   * HCPpipelines templates available at /home/tong/HCPpipelines (used for fs_LR
#     resample spheres and Conte69 reference). If you don't have HCPpipelines,
#     skip step 06+07 (you'll still get native-mesh myelin maps).
#   * Raw data:
#       rawdata/<subject>/*MPRAGE*.nii.gz  (T1)
#       rawdata/<subject>/*t2_spc*.nii.gz  (T2-SPACE, must be ~isotropic high-res)
#
# Usage:
#   bash run_full_pipeline.sh <subject_id>          # full pipeline
#   bash run_full_pipeline.sh <subject_id> --skip-recon-all   # skip 4-5h recon-all
#                                                              if already done
#
# Total runtime: ~5 hours (dominated by recon-all in step 02).

set -eo pipefail

if [ "$#" -lt 1 ] || [ "$#" -gt 2 ]; then
    echo "usage: $0 <subject_id> [--skip-recon-all]"
    exit 1
fi

SUBJECT="$1"
SKIP_RECON_ALL=0
[ "${2:-}" = "--skip-recon-all" ] && SKIP_RECON_ALL=1

DIR="$(dirname "$(readlink -f "$0")")"

step() {
    echo
    echo "========================================================================"
    echo "  $1"
    echo "========================================================================"
}

step "[01] T2 → T1 initial registration (FSL flirt MI 6-DOF)"
bash "$DIR/01_register_t2_to_t1.sh" "$SUBJECT"

if [ $SKIP_RECON_ALL -eq 0 ]; then
    step "[02] FreeSurfer recon-all -all -T2pial   (4-5 hours)"
    bash "$DIR/02_recon_all.sh" "$SUBJECT"
else
    step "[02] (skipped) FreeSurfer recon-all"
fi

step "[02b] FS-BBR + HCP one-step interp T2→T1 (replaces step 01's MI alignment)"
bash "$DIR/02b_extract_fs_bbr_t2.sh" "$SUBJECT"

step "[03] Convert FS surfaces → GIFTI + compute midthickness"
bash "$DIR/03_convert_surfaces.sh" "$SUBJECT"

step "[04] Compute myelin map (HCP CreateMyelinMaps core algorithm)"
bash "$DIR/04_myelin_map.sh" "$SUBJECT"

step "[05a] Glasser 2011 surface outlier correction (2 SD)"
python "$DIR/05_outlier_correction.py" "$SUBJECT"

step "[06] Resample native mesh → fs_LR 164k space"
# Wipe stale fs_LR_164k from any prior run before recomputing
rm -rf "/media/tong/hdd_2/data/myelin_map/derivatives/myelin_map/${SUBJECT}/fs_LR_164k"
bash "$DIR/06_resample_to_fs_LR.sh" "$SUBJECT"

step "[07] Reference-based bias correction (Conte69 atlas)"
bash "$DIR/07_myelin_map_bc.sh" "$SUBJECT"

step "[08] Resample BC maps back to native mesh"
bash "$DIR/08_resample_bc_to_native.sh" "$SUBJECT"

step "[05b] Export VTK PolyData for ParaView"
python "$DIR/05_export_vtk.py" "$SUBJECT"

echo
echo "========================================================================"
echo "  Pipeline complete for ${SUBJECT}"
echo "========================================================================"
echo
echo "Outputs under: derivatives/myelin_map/${SUBJECT}/"
echo "  Native MyelinMap_BC_refMean (recommended): "
echo "    {L,R}.MyelinMap_BC_refMean.native.func.gii"
echo "    {L,R}.SmoothedMyelinMap_BC_refMean.native.func.gii"
echo "  CIFTI (for wb_view):"
echo "    fs_LR_164k/MyelinMap_BC_refMean.164k_fs_LR.dscalar.nii"
echo "    fs_LR_164k/SmoothedMyelinMap_BC_refMean.164k_fs_LR.dscalar.nii"
echo "  ParaView:"
echo "    vtk/${SUBJECT}_both_midthickness_myelin.vtp"
echo
echo "Recommended QC:"
echo "  python $DIR/../qc/qc_step01.py ${SUBJECT}      # T2→T1 alignment"
echo "  python $DIR/../qc/qc_myelin_map.py ${SUBJECT}  # myelin surface + histogram"
echo "  python $DIR/../qc/qc_bc_comparison.py ${SUBJECT}  # BC vs Conte69"
