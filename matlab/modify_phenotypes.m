
function modify_phenotypes(config)
    % Function to modify UKB phenotypes concat then in one table and save
    % Inputs:
    %   config: A struct containing paths and configurations
    % Author:
    %   Neda Sardaripour
    %
    % Last Updated:
    %   August 2024    
    
    data_path = config.data_path;

    % Create output directory if it doesn't exist
    if ~exist(config.output_path, 'dir')
        mkdir(config.output_path);
    end

    % Load data
    volume_data = readtable(fullfile(data_path, 'UKB_gdpr_Vol_FS.csv'));
    thickness_data = readtable(fullfile(data_path, 'UKB_gdpr_Thick_FS.csv'));
    area_data = readtable(fullfile(data_path, 'UKB_gdpr_Area_FS.csv'));

    % Define regions
    idx = config.region_indices;

    % Sum and average parcels for the specified regions
    volume_data_modif = sum(table2array(volume_data(:, idx)), 2);
    thickness_data_modif = mean(table2array(thickness_data(:, idx)), 2, 'omitnan');
    area_data_modif = sum(table2array(area_data(:, idx)), 2);

    % Save modified data
    save_modified_data(volume_data.ID, volume_data_modif, config.output_path, 'Volume_data.csv', config.volume_labels);
    save_modified_data(thickness_data.ID, thickness_data_modif, config.output_path, 'Thickness_data.csv', config.thickness_labels);
    save_modified_data(area_data.ID, area_data_modif, config.output_path, 'Area_data.csv', config.area_labels);

    % Combine all phenotypes and save
    phenotypes = [volume_data_modif, thickness_data_modif, area_data_modif];
    combined_labels = [config.volume_labels, config.thickness_labels, config.area_labels];
    save_modified_data(volume_data.ID, phenotypes, config.output_path, 'phenotypes.csv', combined_labels);
end



function save_modified_data(ids, data, save_path, filename, labels)
    var_names = [{'IDs'}, labels];
    data_table = array2table([ids, data], 'VariableNames', var_names);
    writetable(data_table, fullfile(save_path, filename), 'Delimiter', '\t');
end
