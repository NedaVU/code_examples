function ResampledData = aseg_resample(subj, InputData, RefData)
%
% Script for resampling FreeSurfer segmentation file using Mrtrix3 software.
%
% Input: InputData:  aseg+aparc.mgz  [256x256x256]  
%        RefData  :  NIFTI file  
%        subj     :  UKB subject ID
%
% Funtion description:
% 1. convert label orders starting from 1 and in consecutive integers : fs_default.txt
%
%         we are interested in these ROIs
%         names =  {'ctx-lh-caudalanteriorcingulate';'ctx-rh-caudalanteriorcingulate';
%             'ctx-lh-rostralanteriorcingulate';'ctx-rh-rostralanteriorcingulate';
%             'ctx-lh-caudalmiddlefrontal';'ctx-rh-caudalmiddlefrontal';
%             'ctx-lh-rostralmiddlefrontal';'ctx-rh-rostralmiddlefrontal';
%             'ctx-lh-frontalpole';'ctx-rh-frontalpole';
%             'ctx-lh-lateralorbitofrontal';'ctx-rh-lateralorbitofrontal';
%             'ctx-lh-medialorbitofrontal';'ctx-rh-medialorbitofrontal';
%             'ctx-lh-superiorfrontal';'ctx-rh-superiorfrontal';
%             'Left-Hippocampus';'Right-Hippocampus';
%             'Left-Amygdala';'Right-Amygdala';
%             'Left-Accumbens-area';'Right-Accumbens-area';
%             'Left-Putamen';'Right-Putamen';
%             'Left-Caudate';'Right-Caudate';
%             'Left-Cerebellum-Cortex';'Right-Cerebellum-Cortex'};  
%         labels =  [2 51 25 74 3 52 26 75 31 80 11 60 13 62 27 76 40 47 41 48 42 49 38 45 37 44 35 84];
%
% 2. regrid "aparc+aseg.mgz" into the higher
%    resolution grid defined by diffusion data
%
% Author: Neda Sardaripour, Updated August 2023

% path to refrence file 

subj = 'sub-5505069';

main_path = fullfile('/home/sardarn/test2/BIDS/UKBB/derivatives/');

% Ref_path = fullfile('/data1/datasets/hcp/', subj,'T1w/');% hcp
Ref_path = fullfile(main_path, subj,'/ConnectomeSpecial');
RefData = 'b0.nii.gz';

% path to fresurfer segmentation output  (aseg+aparc.mgz)
aseg_path = fullfile(main_path, subj, '/freesurfer/freesurfer/mri/');
InputData = 'aparc+aseg.mgz';

% path to freesurfer labels and necessary toolbox
LUT_path = fullfile('/data1/rubinov_lab/Neda/MyPhD/hcp_phenotypes'); 
MRtrix_path = fullfile('/data1/rubinov_lab/brain_genomics/bin/');

% write path
% output_path = fullfile('/data1/rubinov_lab/brain_genomics/data_HCP/aseg_regrid');% for HCP data
output_path = fullfile(main_path, subj, '/Desikan_Killiany');
if ~exist(output_path, 'dir')
    mkdir(output_path);
    disp(['/Desikan_Killiany dir created: ' subj]);
end


if ~exist(fullfile(output_path, "nodes.nii.gz"))
    %----------------------------------------------------------------
    %               Converting aparc+aseg labels
    %----------------------------------------------------------------
    % InputData = aseg+aparc.mgz
    command1 = join([...
        "singularity exec --bind /data1:/data1"
        fullfile(MRtrix_path, "MRtrix3.sif");
        "labelconvert";
        fullfile(aseg_path, InputData);
        fullfile(LUT_path, "FreeSurferColorLUT.txt");  % Freesurfer lookup table
        fullfile(MRtrix_path, '/mrtrix3//share//mrtrix3//labelconvert//fs_default.txt'); % ref lookup
        fullfile(output_path ,"nodes.nii.gz")]);

    [status,message] = system(command1);
    assert(status==0, 'labelconvertion error')


    % for k=1:70; imshowpair(node_data(:,:,k),b0_data(:,:,k));pause;end


    %----------------------------------------------------------------
    %             Regriding / resampling data
    %                 T1 to DWI space
    %----------------------------------------------------------------
    % This will take the nodes,
    % regrid it to the same field of view, resolution, and strides
    % (how the image is written) as the refrence resolution image!

    command2 = join([...
        "singularity exec --bind /data1:/data1"
        fullfile(MRtrix_path, "MRtrix3.sif");
        "mrgrid";
        fullfile('/data1/rubinov_lab/Neda/temp', "nodes.nii.gz");
        "regrid"
        fullfile('/data1/rubinov_lab/Neda/temp', "nodes_regrid.nii.gz");
        "-template"
        fullfile('/panfs/accrepfs.vampire/', Ref_path, RefData);
        "-interp nearest -strides"
        fullfile('/panfs/accrepfs.vampire/', Ref_path, RefData)]);

    [status,message] = system(command2);
    assert(status==0, 'regriding error')
end

% load resampled data
ResampledData = niftiread(fullfile(output_path, subj ,"nodes_regrid.nii.gz"));

end
