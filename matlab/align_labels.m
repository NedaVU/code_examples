% fsl commands

% register b0 image to T1 image 
%output: "b0_to_T1.mat" and "b0_to_T1.nii.gz"

% epi_reg \
% --epi=/path/to/b0.nii.gz \
% --t1=/path/to/T1.nii.gz \
% --t1brain=/path/to/T1_brain.nii.gz \
% --out=/path/to/output/b0_to_T1

% Construct the epi_reg command
command = char([...
    "/data1/rubinov_lab/bin/fsl/bin/epi_reg" +...
    " --epi=" + fullfile('/path/to', 'b0.nii.gz') + ...
    " --t1=" + fullfile('/path/to', 'T1.nii.gz') + ...
    " --t1brain=" + fullfile('/path/to', 'T1_brain.nii.gz') + ...
    " --out=" + fullfile(output_path, 'b0_to_T1')]);

[status, cmdout] = system(command);
assert(status == 0, 'epi_reg command failed: %s', cmdout);


% apply the transformation to segmentation file (aparc+aseg.mgz)
% output: aparc+aseg_alignedtoT1.nii.gz

% Construct the flirt command
command = char([...
    "/data1/rubinov_lab/bin/fsl/bin/flirt" +...
    " -in " + fullfile('/path/to', 'aseg+aparc.mgz') + ...
    " -ref " + fullfile(output_dir, 'b0_to_T1.nii.gz') + ...
    " -out " + ullfile(output_dir, 'aparc+aseg_alignedtoT1.nii.gz') + ...
    " -applyxfm -init " + fullfile(output_dir, 'b0_to_T1.mat') + ...
    " -interp nearestneighbour"]);

[status, cmdout] = system(command);
assert(status == 0, 'flirt command failed: %s', cmdout);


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

% singularity exec --bind /data1:/data1 /path/to/MRtrix3.sif labelconvert \
% /path/to/aparc+aseg_alignedtoT1.nii.gz \
% /path/to/FreeSurferColorLUT.txt \
% /path/to/fs_default.txt \
% /path/to/output/nodes.nii.gz
% 

if ~exist(fullfile(output_path, "nodes_aligned.nii.gz"))
    %----------------------------------------------------------------
    %               Converting aparc+aseg labels
    %----------------------------------------------------------------
    % InputData = aseg+aparc.mgz
    command1 = join([...
        "singularity exec --bind /data1:/data1"
        fullfile(MRtrix_path, "MRtrix3.sif");
        "labelconvert";
        fullfile(aseg_path, nodes_aligned);
        fullfile(LUT_path, "FreeSurferColorLUT.txt");  % Freesurfer lookup table
        fullfile(MRtrix_path, '/mrtrix3//share//mrtrix3//labelconvert//fs_default.txt'); % ref lookup
        fullfile(output_path ,"nodes.nii.gz")]);

    [status,message] = system(command1);
    assert(status==0, 'labelconvertion error')

end


