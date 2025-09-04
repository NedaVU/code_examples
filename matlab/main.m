% The pipeline includes 
% initialization, extraction of structural phenotypes. All paths, variables, and settings are 
% configured through a centralized configuration file (`config.m`).
%
% The pipeline follows these main steps:
% 1. Initialize the environment and set up paths (`startup_phenotypes`).
% 2. Extract and process structural data from FreeSurfer outputs (`process_structural_data`).
%
% Usage:
%   Simply run this script to execute the entire pipeline:
%       run_pipeline.m
%
% Dependencies:
%   - A properly configured `config.m` file with all necessary paths and settings.
%   - MATLAB environment with access to the required toolboxes and functions.
%
%   Neda Sardaripour
%   August 2024
%
%
%
addpath('/fs1/rubinov_lab/Neda/MyPhD/NeuroGenomics-Network/ukb_phenotypes/modular-code/matlab');

% Load configuration 
config = config();


%% -------- extract phenotypes ------
try 
    config = startup_phenotype(config);
    
    process_structural_data(config);

catch ME
    fprintf('Error occurred: %s\n', ME.message);
    rethrow(ME);
end
