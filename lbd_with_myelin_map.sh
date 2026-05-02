#!/bin/bash
# lbd.sh with T1w/T2w cortical myelin map integration.
#
# Input layout: same as lbd.sh, plus a T2-SPACE acquisition per subject:
#   <subject>/T2/T2.nii.gz       raw T2-SPACE (~1mm isotropic, skull on)
#
# What's added vs. lbd.sh (search "[MYELIN]" tags):
#   1) T2dir variable
#   2) T2 → T1raw → coregT1 composed registration (HCP-style, single spline)
#   3) recon-all gets -T2 -T2pial flags so it writes T2raw.lta / T2raw.mgz
#   4) compute_myelin_map_lbd.sh after mris_convert (writes .func.gii myelin maps)
#   5) inject_myelin_into_lbd_vtk.py before resample_single_subject.py
#      (so the resample carries 10 myelin arrays into the 163842-vertex vtks
#       that gyralnet / 3-hinge / tracemap consume)
#
# Output: <subject>/myelin_map/  (full HCP-style outputs)
#         + myelin scalars embedded in lbd's existing .vtk files
#
# DTI / fiber / gyralnet / tracemap pipeline is unchanged.

set -e

INPUTDIR="/home/cxc/Documents/dti_script_test/Test2"

# [MYELIN] path to the hcp_myelin_map/ scripts (sibling folder of this file)
MYELIN_PIPELINE_DIR="$(dirname "$(readlink -f "$0")")/hcp_myelin_map"


process_subject() {
    subject_dir="$1"
    [ -d "$subject_dir" ] || exit 0
    SUBJECT_ID=$(basename "$subject_dir")
    echo "==== Processing subject: $SUBJECT_ID ===="

    diffdir=${subject_dir}/DTI
    T1dir=${subject_dir}/T1
    T2dir=${subject_dir}/T2          # [MYELIN] raw T2-SPACE input dir
    ATLASDIR=${subject_dir}/atlas
    regimg=${diffdir}/data_mask.nii.gz
    SUBJECT_ID=$(basename "$subject_dir")
    FS_SD="${T1dir}/freesurfer"          # 输出父目录：.../<subject>/T1/freesurfer

    # ---------- Preprocessing ----------
    #---------- T1 skull stripping ----------
    
    # ANTs brain extraction
    # antsBrainExtraction.sh \
    # -d 3 \
    # -a ${T1dir}/T1.nii.gz \
    # -e ./template/T_template0_slice122.nii.gz \
    # -m ./template/T_template0ProbabilityMask.nii.gz \
    # -o ${T1dir}/BE_
    bet ${T1dir}/T1.nii.gz ${T1dir}/T1_bet.nii.gz -f 0.2 -B -m
    fslmaths ${T1dir}/T1_bet.nii.gz -ero ${T1dir}/T1_bet_ero.nii.gz
    mrconvert ${T1dir}/T1_bet_ero.nii.gz ${T1dir}/T1_bet_ero.mif -force
    
    mrconvert ${diffdir}/dwi.nii.gz ${diffdir}/dwi.mif -fslgrad ${diffdir}/dwi.bvec ${diffdir}/dwi.bval -force
    dwidenoise ${diffdir}/dwi.mif ${diffdir}/dwi_denoised.mif -force
    mrdegibbs ${diffdir}/dwi_denoised.mif ${diffdir}/dwi_denoised_unringed.mif -axes 0,1 -force
    dwifslpreproc ${diffdir}/dwi_denoised_unringed.mif ${diffdir}/dwi_denoised_unringed_preproc.mif -pe_dir AP -rpe_none -force
    dwibiascorrect ants ${diffdir}/dwi_denoised_unringed_preproc.mif ${diffdir}/dwi_denoised_unringed_preproc_unbiased.mif -force
    # mrconvert ${diffdir}/dwi_denoised_unringed_preproc_unbiased.mif ${diffdir}/data.nii.gz -export_grad_fsl ${diffdir}/data.bvec ${diffdir}/data.bval -force


    mrconvert ${diffdir}/dwi_denoised_unringed_preproc_unbiased.mif ${diffdir}/dwi_denoised_unringed_preproc_unbiased.nii.gz -export_grad_fsl ${diffdir}/dwi_denoised_unringed_preproc_unbiased.bvec ${diffdir}/dwi_denoised_unringed_preproc_unbiased.bval -force
    python ./dwi_resample.py -dwi ${diffdir}/dwi_denoised_unringed_preproc_unbiased.nii.gz -o ${diffdir}/dwi_denoised_unringed_preproc_unbiased_resampled.nii.gz -t1 ${T1dir}/T1_bet_ero.nii.gz
    mrconvert ${diffdir}/dwi_denoised_unringed_preproc_unbiased_resampled.nii.gz ${diffdir}/dwi_denoised_unringed_preproc_unbiased_resampled.mif -fslgrad ${diffdir}/dwi_denoised_unringed_preproc_unbiased.bvec ${diffdir}/dwi_denoised_unringed_preproc_unbiased.bval -force

    dwi2mask ${diffdir}/dwi_denoised_unringed_preproc_unbiased_resampled.mif ${diffdir}/data_mask.nii.gz -force
    dwi2tensor ${diffdir}/dwi_denoised_unringed_preproc_unbiased_resampled.mif ${diffdir}/tensor.mif -mask ${diffdir}/data_mask.nii.gz -force
    tensor2metric -fa ${diffdir}/dti_FA.nii.gz ${diffdir}/tensor.mif -force
    tensor2metric -adc ${diffdir}/dti_MD.nii.gz ${diffdir}/tensor.mif -force
    tensor2metric -ad ${diffdir}/dti_AD.nii.gz ${diffdir}/tensor.mif -force
    tensor2metric -rd ${diffdir}/dti_RD.nii.gz ${diffdir}/tensor.mif -force

    # ---------- CSD (MSMT-CSD) ----------
    # mrconvert ${diffdir}/dwi.nii.gz ${diffdir}/DSI.mif -fslgrad ${diffdir}/dwi.bvec ${diffdir}/dwi.bval -datatype float32 -stride 0,0,0,1 -quiet -force
    mrconvert ${diffdir}/dwi_denoised_unringed_preproc.mif ${diffdir}/dwi_denoised_unringed_preproc.nii.gz -export_grad_fsl ${diffdir}/dwi_denoised_unringed_preproc.bvec ${diffdir}/dwi_denoised_unringed_preproc.bval -force
    python ./dwi_resample.py -dwi ${diffdir}/dwi_denoised_unringed_preproc.nii.gz -o ${diffdir}/dwi_denoised_unringed_preproc_resampled.nii.gz -t1 ${T1dir}/T1_bet_ero.nii.gz
    mrconvert ${diffdir}/dwi_denoised_unringed_preproc_resampled.nii.gz ${diffdir}/dwi_denoised_unringed_preproc_resampled.mif -fslgrad ${diffdir}/dwi_denoised_unringed_preproc.bvec ${diffdir}/dwi_denoised_unringed_preproc.bval -force

    dwibiascorrect ants ${diffdir}/dwi_denoised_unringed_preproc_resampled.mif ${diffdir}/DSI_bc_resampled.mif -bias ${diffdir}/DSI_biasfield.mif -mask ${regimg} -force
    mrconvert ${diffdir}/DSI_bc_resampled.mif ${diffdir}/DSI_bc_resampled.nii.gz -export_grad_fsl ${diffdir}/DSI_bc_resampled.bvec ${diffdir}/DSI_bc_resampled.bval -force
    # python ./dwi_resample.py -dwi ${diffdir}/DSI_bc.nii.gz -o ${diffdir}/DSI_bc_resampled.nii.gz -t1 ${T1dir}/T1_bet_ero.nii.gz
    # mrconvert ${diffdir}/DSI_bc_resampled.nii.gz ${diffdir}/DSI_bc_resampled.mif -fslgrad ${diffdir}/DSI_bc.bvec ${diffdir}/DSI_bc.bval -force
    dwi2response dhollander ${diffdir}/DSI_bc_resampled.mif ${diffdir}/wm.txt ${diffdir}/gm.txt ${diffdir}/csf.txt -voxels ${diffdir}/voxels.mif -force
    dwi2fod msmt_csd ${diffdir}/DSI_bc_resampled.mif -mask ${regimg} ${diffdir}/wm.txt ${diffdir}/wmfod.mif ${diffdir}/gm.txt ${diffdir}/gmfod.mif ${diffdir}/csf.txt ${diffdir}/csffod.mif -force
    mtnormalise ${diffdir}/wmfod.mif ${diffdir}/wmfod_norm.mif ${diffdir}/csffod.mif ${diffdir}/csffod_norm.mif -mask ${regimg} -force


    
    # ----------denoising and biasfield correction for T1 (optional)----------
    # python t1_denoise.py -i ${T1dir}/T1.nii.gz -o ${T1dir}/T1_denoised.nii.gz -m ${T1dir}/T1_mask.nii.gz --force
    # N4BiasFieldCorrection -d 3 -v 1 -s 4 -b [ 180 ] -c [ 50x50x50x50, 0.0 ] -i ${T1dir}/T1_denoised.nii.gz -o [ ${T1dir}/corrected_T1.nii.gz, ${T1dir}/T1_BiasField.nii.gz ]

    # ---------- 5TT generation & registration ----------
    

    # Step 3: Conditional mrconvert
    if [ -f "${T1dir}/corrected_T1.nii.gz" ]; then
        echo "[info] Using bias-corrected T1 for conversion"
        mrconvert ${T1dir}/corrected_T1.nii.gz ${T1dir}/T1.mif -force
    else
        echo "[warn] Bias-corrected T1 not found, falling back to original T1"
        mrconvert ${T1dir}/T1.nii.gz ${T1dir}/T1.mif -force
    fi
    
    5ttgen fsl ${T1dir}/T1.mif ${T1dir}/5tt_nocoreg.mif -force

    

    dwiextract ${diffdir}/DSI_bc_resampled.mif - -bzero | mrmath - mean ${diffdir}/mean_b0.mif -axis 3 -force
    mrconvert ${diffdir}/mean_b0.mif ${diffdir}/mean_b0.nii.gz -force
    mrconvert ${T1dir}/5tt_nocoreg.mif ${T1dir}/5tt_nocoreg.nii.gz -force
    # fslroi ${T1dir}/5tt_nocoreg.nii.gz ${T1dir}/5tt_vol0.nii.gz 0 1
    # # fslcpgeom ${T1dir}/5tt_vol0.nii.gz ${T1dir}/T1_bet_ero.nii.gz -d
    # flirt -in  ${T1dir}/5tt_vol0.nii.gz \
    #   -ref ${T1dir}/T1_bet_ero.nii.gz \
    #   -applyxfm -usesqform -interp trilinear \
    #   -out ${T1dir}/5tt_vol0.nii.gz

    # Extract white matter probability map and binarize it for seeding
    fslroi ${T1dir}/5tt_nocoreg.nii.gz ${T1dir}/5tt_wm_prob.nii.gz 2 1
    fslmaths ${T1dir}/5tt_wm_prob.nii.gz -thr 0.6 -bin ${T1dir}/wmseg_bi_raw.nii.gz
    flirt -in  ${T1dir}/wmseg_bi_raw.nii.gz \
      -ref ${T1dir}/T1_bet_ero.nii.gz \
      -applyxfm -usesqform -interp nearestneighbour \
      -out ${T1dir}/wmseg_binarized.nii.gz

    # Initial rigid registration
    flirt -in ${diffdir}/mean_b0.nii.gz -ref ${T1dir}/T1_bet_ero.nii.gz -interp trilinear -dof 6 -omat ${T1dir}/diff2struct_rigid.mat -out ${diffdir}/mean_b0_rigid2t1.nii.gz

    # Refine registration using BBR
    flirt -in ${diffdir}/mean_b0.nii.gz \
      -ref ${T1dir}/T1_bet_ero.nii.gz \
      -dof 12 \
      -init ${T1dir}/diff2struct_rigid.mat \
      -omat ${T1dir}/diff2struct_bbr.mat \
      -out ${diffdir}/mean_b0_bbr2t1.nii.gz \
      -cost bbr \
      -wmseg ${T1dir}/wmseg_binarized.nii.gz \
      -schedule ${FSLDIR}/etc/flirtsch/bbr.sch \
      -interp trilinear

    transformconvert ${T1dir}/diff2struct_bbr.mat ${diffdir}/mean_b0.nii.gz ${T1dir}/T1_bet_ero.nii.gz flirt_import ${T1dir}/diff2struct_mrtrix.txt
    mrtransform ${T1dir}/5tt_nocoreg.mif -linear ${T1dir}/diff2struct_mrtrix.txt -inverse ${T1dir}/5tt_coreg.mif
    5tt2gmwmi ${T1dir}/5tt_coreg.mif ${T1dir}/gmwmSeed_coreg.mif

    # ---------- T1 Recon-all ----------
    transformcalc ${T1dir}/diff2struct_mrtrix.txt invert ${T1dir}/struct2diff_mrtrix.txt
    mrtransform ${T1dir}/T1_bet_ero.mif -linear ${T1dir}/diff2struct_mrtrix.txt -inverse ${T1dir}/T1_bet_ero_coreg.mif -force
    mrconvert ${T1dir}/T1_bet_ero_coreg.mif ${T1dir}/T1_bet_ero_coreg.nii.gz -force

    # ---------- [MYELIN] T2 → coregT1 (skull-on, HCP-style composed transforms) ----------
    # T1_bet_ero_coreg has NO skull. Direct MI of skull-on T2 to it gives bad cost.
    # So: register raw T2 to RAW T1 (both skull-on), then compose with T1→coregT1
    # (= inv(diff2struct_bbr.mat)) and apply once with spline. Mirrors HCP's
    # PreFreeSurfer "register raw, accumulate, resample once" policy.
    if [ -f "${T2dir}/T2.nii.gz" ]; then
        echo "[MYELIN] T2 → T1raw (MI) → coregT1 (composed, single spline)"
        # 1) MI: raw T2 → raw T1 (both skull on)
        flirt -in ${T2dir}/T2.nii.gz -ref ${T1dir}/T1.nii.gz \
              -dof 6 -cost normmi -searchcost normmi -interp spline \
              -omat ${T2dir}/T2_to_T1raw.mat \
              -out ${T2dir}/T2_to_T1raw.nii.gz
        # 2) inv of lbd's diff2struct_bbr.mat → struct2diff (T1 → coregT1)
        convert_xfm -omat ${T1dir}/struct2diff_bbr.mat \
                    -inverse ${T1dir}/diff2struct_bbr.mat
        # 3) compose: T2 → coregT1 = (T1→coregT1) ∘ (T2→T1)
        convert_xfm -omat ${T2dir}/T2_to_coregT1.mat \
                    -concat ${T1dir}/struct2diff_bbr.mat ${T2dir}/T2_to_T1raw.mat
        # 4) single-spline resample of raw T2 into coregT1 grid
        applywarp --rel --interp=spline \
                  --in=${T2dir}/T2.nii.gz \
                  --ref=${T1dir}/T1_bet_ero_coreg.nii.gz \
                  --premat=${T2dir}/T2_to_coregT1.mat \
                  --out=${T2dir}/T2_to_coregT1.nii.gz
    else
        echo "[MYELIN] no T2 at ${T2dir}/T2.nii.gz — recon-all will run without -T2pial"
    fi

    mkdir -p "$FS_SD"
    # 如已完成则跳过（避免重复跑）
    if [ -f "${FS_SD}/${SUBJECT_ID}/scripts/recon-all.done" ]; then
        echo "[FS] ${SUBJECT_ID} recon-all 已完成 → ${FS_SD}/${SUBJECT_ID}"
    else
        # 用原始、未去骨、未配准的 T1 作为输入
        # [MYELIN] add -T2 -T2pial when T2 is available so FS writes T2raw.lta /
        # T2raw.mgz (consumed by step 02b in compute_myelin_map_lbd.sh).
        if [ -f "${T2dir}/T2_to_coregT1.nii.gz" ]; then
            recon-all -sd "$FS_SD" -s "$SUBJECT_ID" \
                        -i "${T1dir}/T1_bet_ero_coreg.nii.gz" \
                        -T2 "${T2dir}/T2_to_coregT1.nii.gz" \
                        -T2pial \
                        -all -parallel -openmp 8
        else
            recon-all -sd "$FS_SD" -s "$SUBJECT_ID" \
                        -i "${T1dir}/T1_bet_ero_coreg.nii.gz" \
                        -all -parallel -openmp 8
        fi
    fi


    # ---------- Tractography ----------
    tckgen -act ${T1dir}/5tt_coreg.mif -backtrack -seed_gmwmi ${T1dir}/gmwmSeed_coreg.mif -maxlength 250 -crop_at_gmwmi -cutoff 0.10 -select 200000 -step 1.25 -angle 30  ${diffdir}/wmfod_norm.mif ${diffdir}/tracks_20w.tck -force
    # ---------- Convert TCK to VTK ----------
    tckconvert ${diffdir}/tracks_20w.tck ${diffdir}/tracks_20w.vtk -force
    mrconvert ${T1dir}/gmwmSeed_coreg.mif ${T1dir}/gmwmSeed_coreg.nii.gz -force
    tckmap ${diffdir}/tracks_20w.tck -ends_only -template ${diffdir}/dwi.mif ${diffdir}/endpoint_map.mif 
    # mrview ${diffdir}/dwi.mif -overlay.load ${diffdir}/endpoint_map.mif -overlay.colourmap hot

    # ---------- SIFT2 ----------
    tcksift2 -act ${T1dir}/5tt_coreg.mif -out_mu ${T1dir}/sift_mu.txt -out_coeffs ${T1dir}/sift_coeffs.txt ${diffdir}/tracks_20w.tck ${diffdir}/wmfod_norm.mif ${diffdir}/sift_20w.txt -force

    # ---------- Convert raw file to vtk files ----------
    mris_convert ${FS_SD}/${SUBJECT_ID}/surf/lh.white ${FS_SD}/${SUBJECT_ID}/surf/lh.white.vtk 
    mris_convert ${FS_SD}/${SUBJECT_ID}/surf/rh.white ${FS_SD}/${SUBJECT_ID}/surf/rh.white.vtk 

    mris_convert ${FS_SD}/${SUBJECT_ID}/surf/lh.sphere ${FS_SD}/${SUBJECT_ID}/surf/lh.sphere.vtk 
    mris_convert ${FS_SD}/${SUBJECT_ID}/surf/rh.sphere ${FS_SD}/${SUBJECT_ID}/surf/rh.sphere.vtk 

    mris_convert ${FS_SD}/${SUBJECT_ID}/surf/lh.pial ${FS_SD}/${SUBJECT_ID}/surf/lh.pial.vtk
    mris_convert ${FS_SD}/${SUBJECT_ID}/surf/rh.pial ${FS_SD}/${SUBJECT_ID}/surf/rh.pial.vtk

    # ---------- Convert raw file to vtk files in scanner space (optional) ----------
    mris_convert --to-scanner ${FS_SD}/${SUBJECT_ID}/surf/lh.white ${FS_SD}/${SUBJECT_ID}/surf/lh.white.scanner.vtk 
    mris_convert --to-scanner ${FS_SD}/${SUBJECT_ID}/surf/rh.white ${FS_SD}/${SUBJECT_ID}/surf/rh.white.scanner.vtk 

    mris_convert --to-scanner ${FS_SD}/${SUBJECT_ID}/surf/lh.sphere ${FS_SD}/${SUBJECT_ID}/surf/lh.sphere.scanner.vtk 
    mris_convert --to-scanner ${FS_SD}/${SUBJECT_ID}/surf/rh.sphere ${FS_SD}/${SUBJECT_ID}/surf/rh.sphere.scanner.vtk 

    mris_convert --to-scanner ${FS_SD}/${SUBJECT_ID}/surf/lh.pial ${FS_SD}/${SUBJECT_ID}/surf/lh.pial.scanner.vtk
    mris_convert --to-scanner ${FS_SD}/${SUBJECT_ID}/surf/rh.pial ${FS_SD}/${SUBJECT_ID}/surf/rh.pial.scanner.vtk

    # ---------- [MYELIN] Compute T1w/T2w myelin map ----------
    # Uses T1_bet_ero_coreg + T2_to_coregT1 + FS T2raw.lta to build the HCP one-step
    # interpolation, then runs the full myelin map pipeline (02b → 03 → 04 → 05 → 06
    # → 07 → 08 → vtk). Outputs to <subject>/myelin_map/.
    if [ -f "${T2dir}/T2.nii.gz" ] && [ -f "${FS_SD}/${SUBJECT_ID}/mri/transforms/T2raw.lta" ]; then
        bash ${MYELIN_PIPELINE_DIR}/compute_myelin_map_lbd.sh "${subject_dir}" "${SUBJECT_ID}" \
            || echo "[MYELIN][${SUBJECT_ID}] FAILED — DTI/fiber outputs intact, skipping injection"
    else
        echo "[MYELIN][${SUBJECT_ID}] missing T2 or T2raw.lta — skipping myelin map"
    fi

    # ---------- [MYELIN] Inject myelin scalars into native vtks ----------
    # Adds 10 PointData arrays (MyelinMap, *_BC_refMean, Thickness, CortexMask, …)
    # to lbd's lh/rh.white.vtk + .pial.vtk + .scanner.vtk variants. The next step
    # (resample_single_subject.py) carries them along to the 163842-vertex meshes
    # that gyralnet / 3-hinge / tracemap consume.
    if [ -d "${subject_dir}/myelin_map" ] && [ -f "${FS_SD}/${SUBJECT_ID}/surf/lh.white.vtk" ]; then
        python ${MYELIN_PIPELINE_DIR}/inject_myelin_into_lbd_vtk.py \
               "${subject_dir}" "${FS_SD}/${SUBJECT_ID}" \
            || echo "[MYELIN][${SUBJECT_ID}] vtk injection failed — vtks unchanged"
    fi

    # ---------- Write Value to VTK ----------
    python ./write_value.py --hemi lh rh -s ${SUBJECT_ID} -f

    # ---------- Resample to 164k ----------
    python ./resample_single_subject.py -s ${FS_SD}/${SUBJECT_ID}/surf -t 163842 --hemi lh rh --force

    # ---------- Mapping annotations to the resampled surface ----------
    python ./map_annot_to_resampled.py \
      -s ${FS_SD}/${SUBJECT_ID}/recon_all_result/surf \
      -m lh rh \
      -f
    # ---------- Transfer to DTI space ----------
    python ./transfer_scanner_single_subject.py -s ${FS_SD}/${SUBJECT_ID} --hemi lh rh --force


    

    # ---------- DSI Studio Tractography----------
    # mrconvert ${diffdir}/dwi_denoised_unringed_preproc_unbiased.mif ${diffdir}/dwi_denoised_unringed_preproc_unbiased.nii.gz -force
    # python ./dwi_resample.py -dwi ${diffdir}/dwi_denoised_unringed_preproc_unbiased.nii.gz -o ${diffdir}/dwi_resampled.nii.gz -t1 ${T1dir}/T1_bet_ero.nii.gz

    dsi_studio --action=src --source=${diffdir}/DSI_bc_resampled.nii.gz --bval=${diffdir}/DSI_bc_resampled.bval --bvec=${diffdir}/DSI_bc_resampled.bvec --output=${diffdir}/DSI_bc_resampled.sz
    dsi_studio --action=rec --source=${diffdir}/DSI_bc_resampled.sz --method=1 --param0=1.25
    dsi_studio --action=trk --source=${diffdir}/DSI_bc_resampled.dti.fz --tract_count=500000 --output=${diffdir}/DSI_bc_resampled.tt.gz
    dsi_studio --action=exp --source=${diffdir}/DSI_bc_resampled.dti.fz --export=dti_fa,ad,md,qa,iso
    dsi_studio --action=exp --source=${diffdir}/DSI_bc_resampled.tt.gz --output=${diffdir}/tracks.trk.gz

    gunzip ${diffdir}/tracks.trk.gz
    python ./fiber_vtk_fa_generation.py --trk ${diffdir}/tracks.trk --dti ${diffdir}/DSI_bc_resampled.nii.gz --vtk ${diffdir}/dwi_dsi_track.vtk
    python ./fiber_2_color.py ${diffdir}/dwi_dsi_track.vtk

    # ---------- Gyralnet ----------
    root_dir=$(dirname "$subject_dir")
    python ./gyralnet_fast_refine.py --root_dir "${root_dir}" --subject_id "${SUBJECT_ID}"  -f

    # ---------- Generate 3-hinge adjacency matrix ----------
    python ./generate_3hg_adj_matrix.py --vtk ${subject_dir}/gyralnet_island_resample_163842_scanner/rh_surf_skelenton_allpoints_final_refine.vtk --ids ${subject_dir}/gyralnet_island_resample_163842_scanner/rh_3hinge_ids.txt --out ${subject_dir}/gyralnet_island_resample_163842_scanner/rh_3hg_adj_matrix.txt
    python ./generate_3hg_adj_matrix.py --vtk ${subject_dir}/gyralnet_island_resample_163842_scanner/lh_surf_skelenton_allpoints_final_refine.vtk --ids ${subject_dir}/gyralnet_island_resample_163842_scanner/lh_3hinge_ids.txt --out ${subject_dir}/gyralnet_island_resample_163842_scanner/lh_3hg_adj_matrix.txt

    # ---------- Generate Tracemap ----------
    python ./tracemap.py -s ${subject_dir} -f


    # ---------- Clean up intermediate files (optional) ----------
    rm -f ${diffdir}/dwi.mif \
      ${diffdir}/dwi_denoised.mif \
      ${diffdir}/dwi_denoised_unringed.mif \
      ${diffdir}/dwi_denoised_unringed_preproc.mif \
      ${diffdir}/dwi_denoised_unringed_preproc.nii.gz \
      ${diffdir}/dwi_denoised_unringed_preproc_resampled.* \
      ${diffdir}/dwi_denoised_unringed_preproc_unbiased.nii.gz

    # remove 5TT/registration 
    rm -f ${T1dir}/5tt_nocoreg.mif ${T1dir}/5tt_nocoreg.nii.gz \
    ${T1dir}/5tt_wm_prob.nii.gz ${T1dir}/wmseg_bi_raw.nii.gz

    # 关键产物存在性
    has_core_mri=yes
    for f in mri/T1.mgz mri/brainmask.mgz mri/aseg.mgz mri/wm.mgz; do
      [ -f "${FS_SD}/${SUBJECT_ID}/$f" ] || has_core_mri=no
    done

    has_surfaces=yes
    for f in surf/lh.white surf/lh.pial surf/rh.white surf/rh.pial; do
      [ -f "${FS_SD}/${SUBJECT_ID}/$f" ] || has_surfaces=no
    done

    has_labels=yes
    for f in label/lh.aparc.annot label/rh.aparc.annot; do
      [ -f "${FS_SD}/${SUBJECT_ID}/$f" ] || has_labels=no
    done

    has_stats=yes
    for f in stats/aseg.stats stats/lh.aparc.stats stats/rh.aparc.stats; do
      [ -f "${FS_SD}/${SUBJECT_ID}/$f" ] || has_stats=no
    done

    # 缺失项收集
    missing_items=()
    [ "$has_core_mri" = no ] && missing_items+=("core_mri")
    [ "$has_surfaces" = no ] && missing_items+=("surfaces")
    [ "$has_labels"  = no ] && missing_items+=("labels")
    [ "$has_stats"   = no ] && missing_items+=("stats")
    missing_items_str=""
    if [ ${#missing_items[@]} -gt 0 ]; then
      IFS=';'; missing_items_str="${missing_items[*]}"; IFS=' '
    fi

    # 状态判定
    status="unknown"
    is_running="no"
    [ -f "$ISRUN" ] && is_running="yes"

    if [ -f "$LOG" ] && grep -q "finished without error" "$LOG"; then
      status="complete"
    elif [ -f "$STATUS_LOG" ] && grep -qi "exit status" "$STATUS_LOG"; then
      status="error"
    elif [ "$is_running" = "yes" ]; then
      status="running"
    else
      status="incomplete"
    fi

    # 日志最后一条标记 / 错误或警告
    last_log_flag=""
    last_err=""
    if [ -f "$LOG" ]; then
      last_log_flag="$(grep -E 'finished without error|ERROR|WARN|WARNING' "$LOG" | tail -n 1 | sed 's/,/;/g')"
      last_err="$(grep -E 'ERROR|WARN|WARNING' "$LOG" | tail -n 1 | sed 's/,/;/g')"
    fi

    # 写入每被试 summary
    {
      echo "subject: ${SUBJECT_ID}"
      echo "status: ${status}"
      echo "is_running: ${is_running}"
      echo "has_core_mri: ${has_core_mri}"
      echo "has_surfaces: ${has_surfaces}"
      echo "has_labels: ${has_labels}"
      echo "has_stats: ${has_stats}"
      echo "missing_items: ${missing_items_str}"
      echo "last_log_flag: ${last_log_flag}"
      echo "last_error_or_warn: ${last_err}"
      echo "log_file: ${LOG}"
    } > "${QC_DIR}/summary.txt"

    # 并发安全地汇总到全局 CSV
    LOCK_ROOT="${INPUTDIR:-$(dirname "$subject_dir")}"
    mkdir -p "$LOCK_ROOT"

    QC_CSV="${LOCK_ROOT}/freesurfer_qc.csv"
    LOCKFILE="${LOCK_ROOT}/.freesurfer_qc.lock"

    {
      flock 9
      if [ ! -f "$QC_CSV" ]; then
        echo "subject,status,is_running,has_core_mri,has_surfaces,has_labels,has_stats,missing_items,last_log_flag,last_error_or_warn" > "$QC_CSV"
      fi
      printf "%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n" \
        "${SUBJECT_ID}" \
        "${status}" \
        "${is_running}" \
        "${has_core_mri}" \
        "${has_surfaces}" \
        "${has_labels}" \
        "${has_stats}" \
        "${missing_items_str}" \
        "$(echo "$last_log_flag" | tr -d '\r')" \
        "$(echo "$last_err" | tr -d '\r')" \
        >> "$QC_CSV"
    } 9>"$LOCKFILE"
        if [ "$status" = "complete" ] && \
       [ "$has_core_mri" = "yes" ] && \
       [ "$has_surfaces" = "yes" ] && \
       [ "$has_labels"  = "yes" ] && \
       [ "$has_stats"   = "yes" ]; then

      DEST_DIR="${T1dir}/recon_all_result"
      SRC_DIR="${FS_SD}/${SUBJECT_ID}"

      # 创建目标目录
      mkdir -p "$DEST_DIR"

      # 用 rsync 更安全；尾部斜杠表示拷贝“内容”而非目录本身
      if command -v rsync >/dev/null 2>&1; then
        echo "[FS][${SUBJECT_ID}] QC passed → moving outputs to ${DEST_DIR}"
        rsync -a --delete --info=progress2 "${SRC_DIR}/" "${DEST_DIR}/"
        # 成功后清空源目录
        rm -rf "${SRC_DIR}"
      else
        # 若系统无 rsync，退化为 mv；启用 dotglob 以移动隐藏文件
        echo "[FS][${SUBJECT_ID}] rsync not found, using mv"
        shopt -s dotglob nullglob
        mv "${SRC_DIR}/"* "${DEST_DIR}/" 2>/dev/null || true
        shopt -u dotglob nullglob
        # 尝试删除空源目录
        rmdir "${SRC_DIR}" 2>/dev/null || true
      fi

      echo "[FS][${SUBJECT_ID}] Moved to ${DEST_DIR}"
    else
      echo "[FS][${SUBJECT_ID}] QC not passed, skip moving."
    fi
    python map_annot_to_resampled.py \
    -s ${T1dir}/recon_all_result/surf \
    -m lh rh \
    -f
    
    adjdir="${T1dir}/adj_matrix"
    mkdir -p "$adjdir"

    python generate_3hg_adj_matrix.py --vtk ${T1dir}/gyralnet_island_resample_163842_scanner/lh_surf_skelenton_allpoints_final_refine.vtk \
    --ids ${T1dir}/gyralnet_island_resample_163842_scanner/lh_3hinge_ids.txt \
    --out ${adjdir}/adj_lh.txt \
    --format dense \
    --self-loop
    python generate_3hg_adj_matrix.py --vtk ${T1dir}/gyralnet_island_resample_163842_scanner/rh_surf_skelenton_allpoints_final_refine.vtk \
    --ids ${T1dir}/gyralnet_island_resample_163842_scanner/rh_3hinge_ids.txt \
    --out ${adjdir}/adj_rh.txt \
    --format dense \
    --self-loop
echo "==== Finished subject: $(basename "$subject_dir") ===="
}

export -f process_subject

# Run 16 in parallel
find "$INPUTDIR" -mindepth 1 -maxdepth 1 -type d | parallel -j8 process_subject {}
python build_onehot_from_annot.py -b ${INPUTDIR}
