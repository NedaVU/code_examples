function process_connectome_DKT(config)
%  """" we have a bash script that is doinfg the same thing! """"
% -------------------------------- 
%  The pipeline transform aparc+aseg.mgz segmentation labels into diffusion space.
% Theresulting aligned segmentation is used for further connectome processing.
%
% The main steps in the pipeline are:
%   1. Brain extraction using FSL's BET tool
%   2. Reorientation of diffusion (b0) image to match the T1 orientation using FLIRT
%   3. Registration of the b0 image to T1 space using epi_reg
%   4. Conversion of Freesurfer aparc+aseg.mgz labels to NIfTI format
%   5. Transformation of the aparc+aseg labels into diffusion space using FLIRT
%   6. Label conversion using MRtrix's labelconvert tool to create ROIs
%
% Inputs:
%   config - a structure containing all necessary paths and configurations.
%            This includes paths for subject data, Freesurfer LUT files, 
%            MRtrix paths, and subjects' IDs.
%
% Outputs:
%   The function generates the following outputs in the specified directories:
%     - Reoriented b0 image in the same orientation as T1
%     - Registered b0 image in T1 space
%     - Aligned aparc+aseg labels to T1 space
%     - Final transformed and aligned ROI labels in diffusion space
%
% Dependencies:
%   - FSL (for bet, flirt, and epi_reg commands)
%   - Freesurfer (for mri_convert command)
%   - MRtrix3 (for labelconvert command)
%
% Last Updated:
%   Neda - September 2024

% Initialize variables
valid_subjs = {};
% HCP_rf_label = config.HCP_rf_label;
all_subj = config.all_subj;

for s = 1:length(all_subj)
    disp([s all_subj(s)]);
    subj = int2str(all_subj(s));

    path_seg = fullfile(config.subj_path, '/derivatives', ...
        ['/sub-', subj], '/freesurfer/freesurfer/mri');

    if ~exist(path_seg, 'dir') || isempty(dir(fullfile(path_seg, 'aparc+aseg.mgz')))
        disp(['No data files found for subj ', subj]);
        continue;
    end

    % append subject to valid list
    valid_subjs{end+1} = subj;


    % Define subject-specific paths
    subject_path = fullfile(config.subj_path, ['/derivatives/sub-', subj]);
    connectome_special_path = fullfile(subject_path, 'ConnectomeSpecial');
    output_path = fullfile(subject_path, 'ConnectomeSpecialDKT');
    if ~exist(output_path, 'dir')
        mkdir(output_path);
    end

    % Define file paths
    b0_path = fullfile(connectome_special_path, 'b0.nii.gz');
    t1_path = fullfile(config.subj_path,['/sub-', subj], 'anat', ['/sub-', subj, '_T1w.nii.gz']);
    t1_brain_path = fullfile(output_path, ['/sub-', subj, '_T1w_brain.nii.gz']);

    %---------  Step 1: Brain extraction (bet) ----------
    bet_command = char([...
        '/data1/rubinov_lab/bin/fsl/bin/bet ', ...
        t1_path, ' ', t1_brain_path, ' -R -f 0.3 -g 0']);

    [status, cmdout] = system(bet_command);
    assert(status == 0, ['Brain extraction failed for subject ', '/sub-', subj, ': ', cmdout]);

    % bet QC
    % fsleyes T1w.nii.gz T1w_brain.nii.gz

    % %---------- reorientation: b0 and T1 are not in the same orientation

    % Define flirt command to apply identity transformation (reorient b0 to T1)
    flirt_command = char([...
        '/data1/rubinov_lab/bin/fsl/bin/flirt ', ...
        ' -in ', b0_path, ...
        ' -ref ', t1_path, ...
        ' -out ', fullfile(output_path, 'b0_reoriented.nii.gz'), ...
        ' -usesqform']);

    % Run the flirt command to reorient
    [status, cmdout] = system(flirt_command);
    assert(status == 0, ['flirt reorientation failed for subject ', '/sub-', subj, ': ', cmdout]);

    % Update the b0 path to use the reoriented image
    b0_reoriented_path = fullfile(output_path, 'b0_reoriented.nii.gz');


    %------------- Step 2: Register b0 image to T1 image using epi_reg
    %-----
    epi_reg_command = char([...
        '/data1/rubinov_lab/bin/fsl/bin/epi_reg ', ...
        ' --epi=', b0_reoriented_path, ...
        ' --t1=', t1_path, ...
        ' --t1brain=', t1_brain_path, ...
        ' --out=', fullfile(output_path, 'b0_to_T1')]);

    [status, cmdout] = system(epi_reg_command);
    assert(status == 0, ['epi_reg command failed for subject ', '/sub-', subj, ': ', cmdout]);

    %--------- mri_conver freesurfer command ----------
    %  input .mgz file and output .nii.gz file
    aparc_aseg_mgz = fullfile(subject_path, 'freesurfer', 'freesurfer', 'mri', 'aparc+aseg.mgz');
    aparc_aseg_nii = fullfile(output_path, 'aparc+aseg.nii.gz');

    convert_command = ['mri_convert ', aparc_aseg_mgz, ' ', aparc_aseg_nii];
    [status, cmdout] = system(convert_command);
    assert(status == 0, [' convertion from ', aparc_aseg_mgz, ' to ', aparc_aseg_nii, ' failed: ', cmdout]);


    %---------- Step 3: Apply the transformation to the aparc+aseg.nii file using flirt
    flirt_command = char([...
        '/data1/rubinov_lab/bin/fsl/bin/flirt ', ...
        ' -in ', fullfile(output_path, 'aparc+aseg.nii.gz'), ...
        ' -ref ', fullfile(output_path, 'b0_to_T1.nii.gz'), ...
        ' -out ', fullfile(output_path, 'aparc+aseg_alignedtoT1.nii.gz'), ...
        ' -applyxfm -init ', fullfile(output_path, 'b0_to_T1.mat'), ...
        ' -interp nearestneighbour']);

    [status, cmdout] = system(flirt_command);
    assert(status == 0, ['flirt command failed for subject ', '/sub-', subj, ': ', cmdout]);

    % flirt QC
    % fsleyes T1w.nii.gz b0_to_T1.nii.gz
    % fsleyes T1w.nii.gz aparc_aseg_alignedtoT1.nii.gz

    % Step 4: Convert aparc+aseg labels using labelconvert
    command1 = join([...
        "singularity exec --bind /data1:/data1 ", ...
        fullfile(MRtrix_path, "MRtrix3.sif "), ...
        "labelconvert ", ...
        fullfile(output_path, "aparc+aseg_alignedtoT1.nii.gz "), ...
        fullfile(LUT_path, "FreeSurferColorLUT.txt "), ...
        fullfile(MRtrix_path, "/mrtrix3/share/mrtrix3/labelconvert/fs_default.txt "), ...
        fullfile(output_path, "ROI_only_nodes.nii.gz")]);

    [status, cmdout] = system(command1);
    assert(status == 0, ['labelconvert command failed for subject ', subject_id, ': ', cmdout]);

end

end