function config = startup_phenotype(config)
    % Set paths and define variables for the phenotype pipeline
    % Inputs:
    %   config: A struct containing paths and other configurations
    
    % Add paths to necessary toolboxes
    addpath(fileparts(mfilename('fullpath')))
    addpath(config.fieldtrip_path)
    addpath(config.cifti_matlab_path)


    % UPDATE SAVE AND OUTPUT PATH
    config.save_path = fullfile('/fs1/rubinov_lab/brain_genomics/neuro_phenotypes', 'UKB_gdpr');
    config.output_path = '/data1/rubinov_lab/Neda/MyPhD/ukb_phenotypes/gdpr_data/output/phenotypes/no_reg/modified';

    

    % Mount the GDPR data if not already mounted-> this command need to
    % bashrc file it needs password for mounting data
    if ~exist(config.mount_path, 'dir')
        command = sprintf('sshfs -o default_permissions %s:%s %s', ...
            config.gdpr_server, config.gdpr_remote_path, config.mount_path);
        [status, ~] = system(command);
        assert(status == 0, 'GDPR data mount error');
    else
        disp('Data already mounted.');
    end

    % Load subject list
    subjs_list = readtable(fullfile(config.subj_path, 'participants.tsv'), ...
        'FileType', 'text', 'Delimiter', '\t');

    config.all_subj = subjs_list.eid;
    fprintf('Total subjects: %d\n', length(config.all_subj));

    disp('Paths and variables are set for getting access to raw data');
end
