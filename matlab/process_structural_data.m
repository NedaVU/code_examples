function process_structural_data(config)
    % Function to extract structural phenotypes from UK Biobank data
    % Inputs:
    %   config: A struct containing paths and configurations
    % Author:
    %   Neda Sardaripour
    %
    % Last Updated:
    %   August 2024    

    % Initialize variables
    valid_subjs = {};
    HCP_rf_label = config.HCP_rf_label;
    all_subj = config.all_subj;

    for s = 1:length(all_subj)
        disp([s all_subj(s)]);
        subj = int2str(all_subj(s));
        path_stats = fullfile(config.subj_path, '/derivatives', ...
            ['/sub-', subj], '/freesurfer/freesurfer/stats');

        if ~exist(path_stats, 'dir') || isempty(dir(fullfile(path_stats, '*.stats')))
            disp('No data files found in the directory.');
            continue;
        end

        % Initialize variables for storing data
        Vol = nan(2*length(HCP_rf_label), length(all_subj));
        Area = Vol; Thick = Vol;
        MeanCurv = Vol; GausCurv = Vol;
        FoldInd = Vol; CurvInd = Vol;
        label = cell(2*length(HCP_rf_label), 1);

        for r = 1:length(HCP_rf_label)
            r_nam = HCP_rf_label{r};
            if r < 6
                % Cortical ROIs
                hem = {'L', 'R'};
                for h = 1:length(hem)
                    [tableData, idx] = read_stats(path_stats, hem{h}, r_nam);

                    Vol((2*r-1:2*r), s) = str2double(cell2mat(tableData.GrayVol(idx)));
                    Area((2*r-1:2*r), s) = str2double(cell2mat(tableData.SurfArea(idx)));
                    Thick((2*r-1:2*r), s) = str2double(cell2mat(tableData.ThickAvg(idx)));
                    MeanCurv((2*r-1:2*r), s) = str2double(cell2mat(tableData.MeanCurv(idx)));
                    GausCurv((2*r-1:2*r), s) = str2double(cell2mat(tableData.GausCurv(idx)));
                    FoldInd((2*r-1:2*r), s) = str2double(cell2mat(tableData.FoldInd(idx)));
                    CurvInd((2*r-1:2*r), s) = str2double(cell2mat(tableData.CurvInd(idx)));

                    label(2*r-1:2*r) = {['L_', lower(r_nam)]; ['R_', lower(r_nam)]};
                end
            else
                % Subcortical ROIs
                [tableData, idx] = read_stats(path_stats, [], r_nam);

                Vol((2*r-1:2*r), s) = str2double(cell2mat(tableData.Volume_mm3(idx)));
                label(2*r-1:2*r) = {['L_', lower(r_nam)]; ['R_', lower(r_nam)]};
            end
        end

        % Add subject ID to the list of valid subjects
        valid_subjs{end + 1} = subj;
    end

    % Clean up data matrices (remove columns with all NaNs)
    Vol = Vol(:, ~all(isnan(Vol)));
    Area = Area(:, ~all(isnan(Area)));
    Thick = Thick(:, ~all(isnan(Thick)));
    MeanCurv = MeanCurv(:, ~all(isnan(MeanCurv)));
    GausCurv = GausCurv(:, ~all(isnan(GausCurv)));
    FoldInd = FoldInd(:, ~all(isnan(FoldInd)));
    CurvInd = CurvInd(:, ~all(isnan(CurvInd)));
    valid_subjs = valid_subjs';


    structure = struct('Labels', label, 'eid', valid_subjs, 'Vol', Vol, 'Area', Area, ...
                       'Thick', Thick, 'MeanCurv', MeanCurv, ...
                       'GausCurv', GausCurv, 'FoldInd', FoldInd, ...
                       'CurvInd', CurvInd);


    % ----------    Save results   ------------
    save(fullfile(config.save_path, 'UKB_gdpr_Struct_FS.mat'), 'structure', '-v7.3');

    % Save to CSV files
    export_data_to_csv(valid_subjs, Vol, label, config.save_path, 'UKB_gdpr_Vol_FS.csv');
    export_data_to_csv(valid_subjs, Area, label, config.save_path, 'UKB_gdpr_Area_FS.csv');
    export_data_to_csv(valid_subjs, Thick, label, config.save_path, 'UKB_gdpr_Thick_FS.csv');
    export_data_to_csv(valid_subjs, MeanCurv, label, config.save_path, 'UKB_gdpr_MeanCurv_FS.csv');
    export_data_to_csv(valid_subjs, GausCurv, label, config.save_path, 'UKB_gdpr_GausCurv_FS.csv');
    export_data_to_csv(valid_subjs, FoldInd, label, config.save_path, 'UKB_gdpr_FoldInd_FS.csv');
    export_data_to_csv(valid_subjs, CurvInd, label, config.save_path, 'UKB_gdpr_CurvInd_FS.csv');

    % Save valid subject IDs
    writetable(cell2table(valid_subjs), fullfile(config.save_path, 'UKB_gdpr_eids.txt'), ...
        'WriteVariableNames', false);

    disp('All data has been saved.');
end

function export_data_to_csv(subjs, data, labels, save_path, filename)
    data_wID = [str2double(subjs), data'];
    data_table = array2table(data_wID, 'VariableNames', [{'ID'}, labels']);
    writetable(data_table, fullfile(save_path, filename));
end
