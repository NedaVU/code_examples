function process_diffusional_data(config, atlas)
    % Function to extract diffusional phenotypes from UK Biobank data
    % Inputs:
    %   config: A struct containing paths and configurations
    %   atlas: A flag 'slant' or 'DKT' to specify the atlas type
    % Author:
    %   Neda Sardaripour
    %
    % Last Updated:
    %   October 2024    
    % important note: In MATLAB, when extract the upper triangle of a matrix (including the diagonal) using logical indexing, the values are extracted column by column, not row by row.
    % %This is because MATLAB uses column-major order for storing arrays in memory and indexing them.

    % Validate atlas flag
    if ~ismember(atlas, {'slant', 'DKT'})
        error('Invalid atlas type. Choose either ''slant'' or ''DKT''.');
    end

    % Load valid subjects
    valid_subjs = table2array(readtable(fullfile(config.save_path, 'UKB_gdpr_eids.txt'), ...
        "Delimiter", "\t"));

    % load connectome labels 
    label_path = '/home/sardarn/test2/ForNeda';
    fs_table = read_fs_labels(fullfile(label_path,'fs_default.txt'));    
    
    % Initialize matrices based on the first subject with valid data
    allsubjs_NumStreamlines = initialize_diffusion_matrices(config.subj_path, valid_subjs, atlas);
    allsubjs_MeanFA = initialize_diffusion_matrices(config.subj_path, valid_subjs, atlas);


    % Process each subject
    for s = 1:length(valid_subjs)
        disp([s valid_subjs(s)]);
        subj = int2str(valid_subjs(s));

        % Determine path based on atlas type
        if strcmp(atlas, 'slant')
            path_conn = fullfile(config.subj_path, '/derivatives', ['/sub-', subj], '/ConnectomeSpecial');
        else
            path_conn = fullfile(config.subj_path, '/derivatives', ['/sub-', subj], '/ConnectomeSpecialDKT');
        end


        if ~isfolder(path_conn) || isempty(dir(fullfile(path_conn, '*.csv')))
            fprintf('Skipping subject %s: No valid data.\n', subj);
            continue;
        end

        % Load data based on atlas type
        conn_NumStreamlines = load_connectome_file(path_conn, 'NUMSTREAMLINES');
        conn_MeanFA = load_connectome_file(path_conn, 'MeanFA');

        if isempty(conn_NumStreamlines) || isempty(conn_MeanFA)
            fprintf('Skipping subject %s: Data is empty.\n', subj);
            continue;
        end

        % Store data for this subject
        allsubjs_NumStreamlines(:, s) = conn_NumStreamlines;
        allsubjs_MeanFA(:, s) = conn_MeanFA;
    end

    %---------  Save results .mat and .csv  --------------
    save(fullfile(config.save_path, sprintf('allsubjs_NumStreamlines_%s_LRavg.mat', atlas)), 'allsubjs_NumStreamlines', '-v7.3');
    save(fullfile(config.save_path, sprintf('allsubjs_MeanFA_%s_LRavg.mat', atlas)), 'allsubjs_MeanFA', '-v7.3');

    export_data_to_csv(valid_subjs, allsubjs_NumStreamlines, config.save_path, sprintf('allsubjs_NumStreamlines_%s_LRavg', atlas));
    export_data_to_csv(valid_subjs, allsubjs_MeanFA, config.save_path, sprintf('allsubjs_MeanFA_%s_LRavg', atlas));
end

function export_data_to_csv(subjs, data, save_path, filename)
    data_wID = [subjs, data'];
    data_table = array2table(data_wID, 'VariableNames', [{'IDs'}, arrayfun(@(x) sprintf('Var%d', x), 1:size(data, 1), 'UniformOutput', false)]);
    writetable(data_table, fullfile(save_path, [filename '.csv']), Delimiter='\t');
end

function output = initialize_diffusion_matrices(subj_path, subjs, atlas)
    for s = 1:length(subjs)
        subj = int2str(subjs(s));

        % Determine path based on atlas type
        path_conn = fullfile(subj_path, '/derivatives', ['/sub-', subj], ...
            ['/ConnectomeSpecial', atlas]);

        if isfolder(path_conn) && ~isempty(dir(fullfile(path_conn, '*.csv')))
            output = load_connectome_file(path_conn, 'MeanFA');
            if ~isempty(output)
                n_elements = length(output);
                output = nan(n_elements, length(subjs));
                return;
            end
        end
    end
    error('No valid subjects with connectome data found.');
end


function out = load_connectome_file(path, data_type)
    % Function to load and visualize the connectome matrix based on the specified data type
    % path - Path to the connectome directory
    % data_type - Type of data ('NUMSTREAMLINES', etc.)

    % Use wildcard (*) to match any characters after 'CONNECTOME_Weight_%s'
    csv_file = dir(fullfile(path, sprintf('CONNECTOME_Weight_%s*_LRavg.csv', data_type)));

    if ~isempty(csv_file)
        % Read the connectome matrix
        output = table2array(readtable(fullfile(path, csv_file(1).name), 'Delimiter', ','));
        % Extract upper triangular part of the matrix 
        % out = output(triu(true(size(output)), 1));  %excluding the diagonal
        out = output(triu(true(size(output)))); % including diagonal
    else
        out = [];
    end
end



function fs_table = read_fs_labels(file_path)
    % Function to read FreeSurfer labels, parse relevant data, and rename columns
    % Input: 
    %   file_path - Path to the fs_default.txt file
    % Output: 
    %   fs_table - MATLAB table with renamed columns and the index as a double

    % Open the file for reading
    fid = fopen(file_path, 'r');
    
    if fid == -1
        error('Could not open the file.');
    end
    
    % Initialize a counter to track line numbers
    line_num = 0;
    
    % Initialize cell arrays for storing headers and data
    headers = {};
    data = {};
    
    % Read each line of the file
    while ~feof(fid)
        line = fgetl(fid);  % Get one line
        line_num = line_num + 1;
        
        % Skip lines that are comments (#) or empty lines
        if isempty(line) || startsWith(line, '#')
            continue;
        end
        
        % If it's line 18, read it as headers
        if line_num == 18
            headers = {'Index', 'Abbreviation', 'Label', 'R', 'G', 'B', 'A'};  % Set headers manually
            continue;
        end
        
        % If it's past line 18, collect the data
        if line_num > 18
            % Split the line based on spaces/tabs
            split_line = strsplit(strtrim(line));
            
            % Append the split line to the data cell array
            data = [data; split_line];
        end
    end

    fclose(fid);
    
    % Convert the first column (Index) to double
    for i = 1:length(data)
        data{i,1} = str2double(data{i,1});  % Convert first column to double
    end
    
    % Convert the data from cell array into a table
    fs_table = cell2table(data, 'VariableNames', headers);
    
    % Display the table
    %disp(fs_table);
end


