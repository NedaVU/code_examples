
% RUN_PIPELINE - Executes the complete NeuroGenomics-Network pipeline.
%
% The pipeline includes 
% initialization, extraction of structural and diffusion phenotypes, and 
% modification of phenotype data. All paths, variables, and settings are 
% configured through a centralized configuration file (`config.m`).
%
% The pipeline follows these main steps:
% 1. Initialize the environment and set up paths (`startup_phenotypes`).
% 2. Extract and process structural data from FreeSurfer outputs (`process_structural_data`).
% 3. Extract and process diffusion data related to brain connectivity (`process_diffusion_data`).
% 4. Modify and save phenotypic data for downstream analysis (`modify_phenotypes`).
%
% Usage:
%   Simply run this script to execute the entire pipeline:
%       run_pipeline.m
%
% Dependencies:
%   - A properly configured `config.m` file with all necessary paths and settings.
%   - MATLAB environment with access to the required toolboxes and functions.
%
% Author:
%   Neda Sardaripour
%
% Last Updated:
%   August 2024
%
% See Also:
%   config.m, startup_phenotype.m, process_structural_data.m, process_diffusional_data.m, modify_phenotypes.m
%
% Example:
%   To run the entire pipeline, just run this script:
%       run_pipeline.m
%
% This script is part of the NeuroGenomics-Network project, which aims to 
% integrate neuroimaging and genomics data to understand the structural 
% and functional organization of the human brain.
%
addpath('/fs1/rubinov_lab/Neda/MyPhD/NeuroGenomics-Network/ukb_phenotypes/modular-code/matlab');

% Load configuration 
config = config();


%% -------- extract phenotypes ------
try 
    config = startup_phenotype(config);
    
    process_structural_data(config);

    %process_diffusional_data(config, 'DKT');

    %modify_phenotypes(config); % modify regional phenotypes

catch ME
    fprintf('Error occurred: %s\n', ME.message);
    rethrow(ME);
end


%%  -------- connectome - DK atlas ------
% try
%     config = startup_connectome(config);
%     process_connectome_DKT(config);
% 
% catch ME
%     fprintf('Error occurred: %s\n', ME.message);
%     rethrow(ME);
% end





