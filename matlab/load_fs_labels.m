function [name_output, fullname_output, ord] = load_fs_labels(lut_file, Sort)
%
% Description:
% This function reads a FreeSurfer label file (LUT) and processes the labels 
% based on user-specified flags for sorting the labels. It returns both the 
% abbreviations and full names of the labels in the sorted or original order.
%
% Inputs:
%   lut_file - Path to the LUT file containing FreeSurfer labels (string).
%   Sort     - Logical flag (true/false). If true, the function sorts the
%              labels based on their abbreviations and returns the sorting order.
%
% Outputs:
%   name_output    - The abbreviations of the labels, either sorted (if Sort=true) 
%                    or unsorted (if Sort=false).
%   fullname_output - The full names of the labels, either sorted (if Sort=true) 
%                     or unsorted (if Sort=false).
%   ord            - The sorting order, which can be applied to reorder the connectome matrix.
%                    If Sort=false, ord contains the indices of the original order.
%
% Example:
%   % To sort labels and return the sorting order:
%   [sorted_labels, ord] = load_fs_labels(lut_file, true);
%
%   % To return labels in original order:
%   [unsorted_labels, ord] = load_fs_labels(lut_file, false);
%
% Author: Neda Sardaripour
% Date: October 2024
% ------------------------------------------------------------------------

    % Load the LUT file with labels, ignoring lines that start with '#'
    fileID = fopen(lut_file, 'r');
    label_data = textscan(fileID, '%d %s %s %d %d %d %d', 'CommentStyle', '#', 'Delimiter', ' ', 'MultipleDelimsAsOne', 1);
    fclose(fileID);

    % Convert the data into a table
    label_table = table(label_data{1}, label_data{2}, label_data{3}, label_data{4}, label_data{5}, label_data{6}, label_data{7}, ...
                        'VariableNames', {'ID', 'Abbreviation', 'Description', 'R', 'G', 'B', 'A'});

    % Remove the entry where ID is 0
    label_table(label_table.ID == 0, :) = [];

    % Find IDs that are repeating more than once (if needed, though no output)
    unique_ids = unique(label_table.ID);
    repeated_ids = unique_ids(histc(label_table.ID, unique_ids) > 1);

    if ~isempty(repeated_ids)
        fprintf('Abbreviations for repeated IDs:\n');
        for i = 1:length(repeated_ids)
            repeated_idx = label_table.ID == repeated_ids(i);
            fprintf('ID: %d, Abbreviation: %s\n', repeated_ids(i), label_table.Abbreviation{find(repeated_idx, 1)});
        end
    end

    % Sort the labels if the Sort flag is true
    if Sort
        % Sort the abbreviations and full names
        [~, idx] = unique(label_table.ID);  % Remove duplicates based on ID
        name = string(label_table.Abbreviation(idx));
        full_name = string(label_table.Description(idx));
        
        % Sort the labels alphabetically by abbreviations
        [~, ord] = sort(name);

        % Apply the sorted order
        name_output = name(ord);
        fullname_output = full_name(ord);
    else
        % No sorting, keep original order
        [~, ord] = unique(label_table.ID);  % Keep original order without duplicates
        name_output = string(label_table.Abbreviation(ord));
        fullname_output = string(label_table.Description(ord));
    end
end
