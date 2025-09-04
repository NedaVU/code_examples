%% Script for Extracting Structural Phenotypes from UK Biobank Data
% 
% This script processes structural phenotypes: Volume, Area, Thickness,
% Mean and Gausian Curvature, and folding Index.
% specifically using FreeSurfer-derived output files.
%
% Data Source: gdpr server (MASI lab -Dr. Landman's research group)
%
% The script performs the following steps:
% 2. Iterates through each subject
% 4. call read_stats() function to read  data for regions of interest(HCP_rf_label).
% 5. Saves the data structure containing all measures into `.mat` and '.csv' files.
% 6. Outputs the list of valid subjects to a `.txt` file.
%
% Dependencies:
% - This script assumes that the `read_stats()` and `processing_startup()` functions are available 
% - Requires the `all_subj` list containing all subject IDs to be processed.
% - Assumes FreeSurfer directories and `.stats` files are present in the specified paths.
% 
% Author: Neda Sardaripour
% Updated: August 2024


processing_startup();

%% list to store subjects with valid data
valid_subjs= {};

for s=1:length(all_subj)
    disp([s all_subj(s)]);

    subj = int2str(all_subj(s));

    path_stats = fullfile(subj_path, '/derivatives', ['/sub-',subj], '/freesurfer/freesurfer/stats');


    % Check if structural directories exist and contain data
    if ~exist(path_stats, 'dir')
        disp('Directory does not exist.');
        continue;
    end

    % Verify if relevant data files exist
    if isempty(dir(fullfile(path_stats, '*.stats')))
        disp('No data files found in the directory.');
        continue;
    end

    % Initialize variables for storing data
    Vol_LR = struct();
    Area_LR = struct();
    Thick_LR = struct();
    MeanCurv_LR = struct();
    GausCurv_LR = struct();
    FoldInd_LR = struct();
    CurvInd_LR = struct();


    for r=1:length(HCP_rf_label)
        r_nam = HCP_rf_label{r};
        display(r_nam)

        if r<6
            %Cortical ROIs
            % load data
            hem = {'L', 'R'};
            Vol_LR = {};

            for h=1:length(hem)
                disp([hem{h}, '-hemisphere'])
                %------------------------------------------------
                %                  Volume - ROI
                %------------------------------------------------
                [tableData, idx] = read_stats(path_stats, hem{h}, r_nam);
                % Convert cell array to double array
                Vol_LR.(hem{h}) = cellfun(@str2double, tableData.GrayVol(idx));
                Area_LR.(hem{h}) = cellfun(@str2double, tableData.SurfArea(idx));
                Thick_LR.(hem{h}) = cellfun(@str2double, tableData.ThickAvg(idx));

                MeanCurv_LR.(hem{h}) = cellfun(@str2double, tableData.MeanCurv(idx));
                GausCurv_LR.(hem{h}) = cellfun(@str2double, tableData.GausCurv(idx));

                FoldInd_LR.(hem{h}) = cellfun(@str2double, tableData.FoldInd(idx));
                CurvInd_LR.(hem{h}) = cellfun(@str2double, tableData.CurvInd(idx));

            end

            % store data
            Vol((2*r-1:2*r),s) = [Vol_LR.L; Vol_LR.R];
            Area((2*r-1:2*r),s) = [Area_LR.L; Area_LR.R];
            Thick((2*r-1:2*r),s) = [Thick_LR.L; Thick_LR.R];

            MeanCurv((2*r-1:2*r),s) = [MeanCurv_LR.L; MeanCurv_LR.R];
            GausCurv((2*r-1:2*r),s) = [GausCurv_LR.L; GausCurv_LR.R];

            FoldInd((2*r-1:2*r),s) = [FoldInd_LR.L; FoldInd_LR.R];
            CurvInd((2*r-1:2*r),s) = [CurvInd_LR.L; CurvInd_LR.R];

            label(2*r-1:2*r, 1) = {['L_', lower(r_nam)]; ['R_',lower(r_nam)]};


        else % Subcortical ROIs

            %------------------------------------------------
            %                  Volume - ROI
            %------------------------------------------------
            [tableData, idx] = read_stats(path_stats, [] , r_nam);

            % Convert cell array to double array
            Vol_sub = cellfun(@str2double, tableData.Volume_mm3(idx));

            % store data
            Vol((2*r-1:2*r),s) = Vol_sub;

            label(2*r-1:2*r, 1) = {['L_', lower(r_nam)]; ['R_',lower(r_nam)]};
        end
    end
    
    % Add subject ID to the list of valid subjects
    valid_subjs{end + 1} = subj;
end

% Remove columns with all NaN values from Vol, Area, etc.
Vol = Vol(:, ~all(isnan(Vol)));
Area = Area(:, ~all(isnan(Area)));
Thick = Thick(:, ~all(isnan(Thick)));
MeanCurv = MeanCurv(:, ~all(isnan(MeanCurv)));
GausCurv = GausCurv(:, ~all(isnan(GausCurv)));
FoldInd = FoldInd(:, ~all(isnan(FoldInd)));
CurvInd = CurvInd(:, ~all(isnan(CurvInd)));
valid_subjs = valid_subjs';

% Convert each cell to double
valid_subjs_double = cellfun(@str2double, valid_subjs);


%%  store data in a {struct}.mat file

structure = {};
structure.('Labels')=label;
structure.('Vol')=Vol;
structure.('Area')=Area;
structure.('Thick')=Thick;

structure.('MeanCurv')=MeanCurv;
structure.('GausCurv')=GausCurv;
structure.('FoldInd')=FoldInd;
structure.('CurvInd')=CurvInd;

if ~exist(save_path, 'dir')
    mkdir(save_path)
end
save(fullfile(save_path,'UKB_gdpr_Struct_FS.mat'), 'structure', '-v7.3')


% 1. Save `Vol` to CSV
Vol_wID = [valid_subjs_double, Vol'];
Vol_data = array2table(Vol_wID, 'VariableNames', ['ID', label']);
writetable(Vol_data, fullfile(save_path, 'UKB_gdpr_Vol_FS.csv'));

% 2. Save `Area` to CSV
Area_wID = [valid_subjs_double, Area'];
Area_data = array2table(Area_wID, 'VariableNames', ['ID', label']);
writetable(Area_data, fullfile(save_path, 'UKB_gdpr_Area_FS.csv'));

% 3. Save `Thick` to CSV
Thick_wID = [valid_subjs_double, Thick'];
Thick_data = array2table(Thick_wID, 'VariableNames', ['ID', label']);
writetable(Thick_data, fullfile(save_path, 'UKB_gdpr_Thick_FS.csv'));

% 4. Save `MeanCurv` to CSV
MeanCurv_wID = [valid_subjs_double, MeanCurv'];
MeanCurv_data = array2table(MeanCurv_wID, 'VariableNames', ['ID', label']);
writetable(MeanCurv_data, fullfile(save_path, 'UKB_gdpr_MeanCurv_FS.csv'));

% 5. Save `GausCurv` to CSV
GausCurv_wID = [valid_subjs_double, GausCurv'];
GausCurv_data = array2table(GausCurv_wID, 'VariableNames', ['ID', label']);
writetable(GausCurv_data, fullfile(save_path, 'UKB_gdpr_GausCurv_FS.csv'));

% 6. Save `FoldInd` to CSV
FoldInd_wID = [valid_subjs_double, FoldInd'];
FoldInd_data = array2table(FoldInd_wID, 'VariableNames', ['ID', label']);
writetable(FoldInd_data, fullfile(save_path, 'UKB_gdpr_FoldInd_FS.csv'));

% 7. Save `CurvInd` to CSV
CurvInd_wID = [valid_subjs_double, CurvInd'];
CurvInd_data = array2table(CurvInd_wID, 'VariableNames', ['ID', label']);
writetable(CurvInd_data, fullfile(save_path, 'UKB_gdpr_CurvInd_FS.csv'));

disp('All data has been saved to CSV files.');


% save subject ids in a .txt file
subjectIDs = num2str(valid_subjs_double);
fileID = fopen(fullfile(save_path, 'UKB_gdpr_eids.txt'), 'w');
for i = 1:length(valid_subjs_double)
    fprintf(fileID, '%s\n', subjectIDs(i, :));
end
fclose(fileID);


