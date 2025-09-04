function config = config()
    % Configuration for the NeuroGenomics pipeline
    % Author:
    %   Neda Sardaripour
    %
    % Last Updated:
    %   September 2024
    
    config.mount_path = '/panfs/accrepfs.vampire/home/sardarn/test2';
    config.gdpr_server = 'masi-gdpr01.vampire';
    config.gdpr_remote_path = '/fs0';
    
    config.fieldtrip_path = '/data1/rubinov_lab/bin/fieldtrip-20210629/external/freesurfer/';
    config.cifti_matlab_path = '/data1/rubinov_lab/bin/cifti-matlab';
    config.mrtrix_path = '/data1/rubinov_lab/brain_genomics/bin/MRtrix3.sif';
    % Freesurfer lookup table
    config.LUT_path = '/data1/rubinov_lab/Neda/MyPhD/hcp_phenotypes/FreeSurferColorLUT.txt'; 


    
    config.data_path = '/fs1/rubinov_lab/brain_genomics/neuro_phenotypes/UKB_gdpr';
    config.subj_path = fullfile(config.mount_path, '/BIDS/UKBB');
    
    config.HCP_rf_label= {
    'CAUDALANTERIORCINGULATE' %Anterior cingulate
    'ROSTRALANTERIORCINGULATE' %Anterior cingulate
    'CAUDALMIDDLEFRONTAL'%DLPFC
    'ROSTRALMIDDLEFRONTAL'%DLPFC
    'FRONTALPOLE' %(DK atlas)
    %     'LATERALORBITOFRONTAL' % frontal pole (DKT atlas)
    %     'MEDIALORBITOFRONTAL'  % frontal pole (DKT atlas)
    %     'SUPERIORFRONTAL'      % frontal pole (DKT atlas)
    %     'G_and_S_transv_frontopol'% frontal pole (a2009s atlas)
    %     'G_and_S_frontomargin'    % frontal pole (a2009s atlas)
    %     'G_front_sup'             % frontal pole (a2009s atlas)
    %     'G_rectus'                % frontal pole (a2009s atlas)
    'HIPPOCAMPUS'
    'AMYGDALA'
    'ACCUMBENS'
    'PUTAMEN'
    'CAUDATE'
    'CEREBELLUM'};
    
    config.region_indices.AC_idx = [2:5];
    config.region_indices.dlpfc_idx = [6:9];
    config.region_indices.fp_idx = [10:11];
    config.region_indices.hipp_idx = [12:13];
    config.region_indices.amy_idx = [14:15];
    config.region_indices.accum_idx = [16:17];
    config.region_indices.put_idx = [18:19];
    config.region_indices.caud_idx = [20:21];
    config.region_indices.cereb_idx = [22:23];

    config.volume_labels = {'anterior-cingulate', 'prefrontal-cortex', 'frontal-pole', 'hippocampus', ...
                            'amygdala', 'nucleus_accumbens', 'putamen', 'caudate', 'cerebellar_hemisphere'};
    config.thickness_labels = {'anterior-cingulate', 'prefrontal-cortex', 'frontal-pole'};
    config.area_labels = {'anterior-cingulate', 'prefrontal-cortex', 'frontal-pole'};
end
