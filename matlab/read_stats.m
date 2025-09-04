function [tableData, region_idx] = read_stats(filepath, hemisphere, region_name)
% 
% Description: This function reads data from a ".stats" file and converts it into a table format. 
% It extracts the desired information, including column headers and structure data, and returns a table with the extracted data.
% 
% Input:
% - filepath: The path to the directory containing the ".stats" file.
%   based on two parcellations:
%   a2009s atlas: {subject_id}.aparc.DKTatlas40.stats
%   DK atlas:     {hemisphere}.aparc.stats
% 
% Output:
% - tableData: A table containing the extracted data from the ".stats" file, with column headers and structure data.
% 
% Usage example:
% filepath = 'C:\data\stats_files';
% tableData = read_stats(filepath);
% 
% Neda Sardaripour, updated August 2023

% ROI string name in proper format & Open the .stats file
switch region_name
    case { 'CAUDALANTERIORCINGULATE'
            'ROSTRALANTERIORCINGULATE' 
            'CAUDALMIDDLEFRONTAL' 
            'ROSTRALMIDDLEFRONTAL'
            'FRONTALPOLE'}

       %cortical - DK atlas
        region_name = strcat(lower(region_name));
        fileID = fopen(fullfile(filepath,[lower(hemisphere),'h.aparc.stats']), 'r');

    case {'LATERALORBITOFRONTAL' 
           'MEDIALORBITOFRONTAL'  
           'SUPERIORFRONTAL'}  
        % frontal pole - DKT atlas
        region_name = strcat(lower(region_name));
        fileID = fopen(fullfile(filepath,[lower(hemisphere),'h.aparc.DKTatlas40.stats']), 'r');

    case {'G_and_S_transv_frontopol'
          'G_and_S_frontomargin'
          'G_front_sup'
          'G_rectus'}
        % frontal pole - Destrieux atlas
        region_name = strcat(region_name);
        fileID = fopen(fullfile(filepath,[lower(hemisphere),'h.aparc.a2009s.stats']), 'r');

    otherwise
        %subcortical
        region_name = strcat(upper(region_name(1)),lower(region_name(2:end))); 
        fileID = fopen(fullfile(filepath,'aseg.stats'), 'r');
end


% MR: replace this with readtable
% Read the file line by line
data = {};
while ~feof(fileID)
    line = fgetl(fileID);
    data = [data; line];
end

% Close the file
fclose(fileID);

% Extract the desired information
structureData = [];
for i = 1:numel(data)

    if ~startsWith(data{i}, '# ')
        % Parse the structure data
        dataInfo = strsplit(data{i}, {'  ',' '});

        % Remove empty cells
        nonEmptyCells = ~cellfun('isempty', dataInfo);
        dataInfo = dataInfo(nonEmptyCells);

        structureData = [structureData; dataInfo];

    elseif startsWith(data{i}, '# ColHeaders')
        % Parse the column information
        colInfo = strsplit(data{i}, ' ');
        colName = strtrim(colInfo(3:end));
        % Remove empty cells
        nonEmptyCells = ~cellfun('isempty', colName);
        colName = colName(nonEmptyCells);
        
    end

end

% Convert cell array to a table
tableData = cell2table(structureData, 'VariableNames', colName);

% get index of specific brain region 
region_idx = contains(tableData.StructName, region_name);

% ignore White-Matter index
idx_wm = find(contains(tableData.StructName, {'White-Matter','wm'}));
if (~isempty(idx_wm))
    region_idx(idx_wm)= 0;
end

end
