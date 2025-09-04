
MOUNT_PATH = '/panfs/accrepfs.vampire/home/sardarn/test2';
SUBJ_PATH = fullfile(MOUNT_PATH, 'BIDS', 'UKBB');
LABELS_DIR = '/data1/rubinov_lab/brain_genomics/bin/mrtrix3/share/mrtrix3/labelconvert';

% Load and sort FS labels using the separate function
lut_file = fullfile(LABELS_DIR, 'fs_default.txt');


% Call the function with sorting enabled
Sort = true;
[name_lr, fullname_labels, ord] = load_fs_labels(lut_file, Sort);
n= size(name_lr, 1);

% Remove hemisphere-specific prefixes and average left and right regions
name_ext = extractAfter(name_lr, ".");
name_avg = name_ext(1:n/2);
fullname_avg = fullname_labels(1:n/2);

% Remove prefixes such as 'Right-', 'Left-', 'ctx-lh-', and 'ctx-rh-' from the first n/2 labels
for j = 1:n/2
    fullname_avg(j) = regexprep(fullname_avg(j), {'Right-', 'Left-', 'ctx-lh-', 'ctx-rh-'}, '');
end



% Loop through all subject directories
subjects_dir = dir(fullfile(SUBJ_PATH, 'derivatives', 'sub-*'));


for s = 1:length(subjects_dir)
    subj_dir = fullfile(subjects_dir(s).folder, subjects_dir(s).name);
    connectome_dir = fullfile(subj_dir, 'ConnectomeSpecialDKT');
    
    % Check if the directory exists
    if ~isfolder(connectome_dir)
        fprintf('Directory %s does not exist. Skipping...\n', connectome_dir);
        continue;
    end
    
    % Find all CSV files in the directory
    csv_files = dir(fullfile(connectome_dir, 'CONNECTOME_*_DKT.csv'));

    for c = 1:length(csv_files)
        % Load the CSV file
        connectome_file = fullfile(csv_files(c).folder, csv_files(c).name);
        W = readmatrix(connectome_file);

        % Sort and reorder based on the label table
        W_ord = W(ord, ord);
        n = size(W_ord, 1);

        % Average left and right hemisphere
        W_new = cat(3, W_ord(1:n/2, 1:n/2), W_ord(n/2+1:end, n/2+1:end));
        W_new = mean(W_new, 3, "omitnan");

        % Save the new matrix with "LRavg" in the filename
        [~, file_name, file_ext] = fileparts(connectome_file);
        new_file_name = fullfile(csv_files(c).folder, strcat(file_name, '_LRavg', file_ext));
        writematrix(W_new, new_file_name);

         %save the labels as .txt
        label_file_name = fullfile(csv_files(i).folder, strcat(file_name, '_LRavg_labels.txt'));
        
        fid = fopen(label_file_name, 'w');
        for j = 1:length(name_avg)
            fprintf(fid, '%s\t%s\n', name_avg{j}, fullname_avg{j});
        end
        fclose(fid);  
        
        
        fprintf('Processed and saved new connectome: %s\n', new_file_name);
    end
end

%% plot average matrix


% Initialize an empty matrix for accumulating the connectomes
W_total = zeros(n/2, n/2);  % We assume the connectome matrices are square and of size n/2 x n/2
num_subjects = 0;  % To keep track of the number of subjects

% Loop through all subject directories
subjects_dir = dir(fullfile(SUBJ_PATH, 'derivatives', 'sub-*'));

for s = 1:length(subjects_dir)
    subj_dir = fullfile(subjects_dir(s).folder, subjects_dir(s).name);
    connectome_dir = fullfile(subj_dir, 'ConnectomeSpecialDKT');
    
    % Check if the directory exists
    if ~isfolder(connectome_dir)
        fprintf('Directory %s does not exist. Skipping...\n', connectome_dir);
        continue;
    end
    

    csv_file = dir(fullfile(connectome_dir, 'CONNECTOME_Weight_NUMSTREAMLINES_Atlas_DKT_LRavg.csv'));
    if ~isempty(csv_file)
        connectome_file = fullfile(csv_file.folder, csv_file.name);
        W = readmatrix(connectome_file);

        % Accumulate the connectome matrix 
        W_total = W_total + W;
        num_subjects = num_subjects + 1;
    end
end

%% If at least one subject was processed, calculate the average connectome
if num_subjects > 0
    W_avg = W_total / num_subjects;

    % Find one of the label files to load labels
    label_file = dir(fullfile(connectome_dir, 'CONNECTOME_Weight_NUMSTREAMLINES_Atlas_DKT_LRavg_labels.txt'));
    
    if ~isempty(label_file)
        % Load the labels from the first label file found
        labels_file_path = fullfile(label_file.folder, label_file.name);
        labels = readtable(labels_file_path, 'Delimiter', '\t', 'ReadVariableNames', false);
        name_avg = labels.Var1;
        fullname_avg = labels.Var2;
    end

    % Visualize the average connectome using imagesc
    figure;
    imagesc(W_avg);
    colorbar;
    title(sprintf('Average Connectome Across %d Subjects', num_subjects));

    % Label the axes with the labels from the .txt file
    xticks(1:length(name_avg));
    yticks(1:length(fullname_avg));
    xticklabels(name_avg);
    yticklabels(fullname_avg);
    xtickangle(90);  
    caxis([0 3e4]);
else
    fprintf('No subjects were processed. No connectomes were averaged.\n');
end


%% If at least one subject was processed, calculate the average connectome
if num_subjects > 0
    W_avg = W_total / num_subjects;

    % Find one of the label files to load labels
    label_file = dir(fullfile(connectome_dir, 'CONNECTOME_Weight_NUMSTREAMLINES_Atlas_DKT_LRavg_labels.txt'));
    
    if ~isempty(label_file)
        % Load the labels from the first label file found
        labels_file_path = fullfile(label_file.folder, label_file.name);
        labels = readtable(labels_file_path, 'Delimiter', '\t', 'ReadVariableNames', false);
        name_avg = labels.Var1;
        fullname_avg = labels.Var2;
    end

    % Apply Louvain Community Detection
    % Use community_louvain from Brain Connectivity Toolbox (BCT)
    % Normalize W_avg to ensure it's symmetric and non-negative
    W_sym = (W_avg + W_avg') / 2;  % Ensure symmetry
    W_sym(W_sym < 0) = 0;  % Ensure non-negative weights
    
    % Apply Louvain community detection
    [community_indices, Q] = community_louvain_mex(W_sym);
    
    % Reorder the matrix based on the community structure
    [~, reorder_idx] = sort(community_indices);
    W_comm = W_sym(reorder_idx, reorder_idx);
    name_avg_reordered = name_avg(reorder_idx); 
    fullname_avg_reordered = fullname_avg(reorder_idx); 

    % Visualize the results
    
    figure;
    % Plot 1: Average connectome
    subplot(1, 2, 1);  % Two plots side by side
    imagesc(W_avg);
    colorbar;
    title(sprintf('Average Connectome Across %d Subjects', num_subjects));
    xticks(1:length(name_avg));
    yticks(1:length(fullname_avg));
    xticklabels(name_avg);
    yticklabels(fullname_avg);
    xtickangle(90);  
    caxis([0 3e4]);
    
    % Plot 2: Community-reordered connectome
    subplot(1, 2, 2);
    imagesc(W_comm);
    colorbar;
    title(sprintf('Community Structure (Q = %.2f)', Q));
    xticks(1:length(name_avg_reordered));
    yticks(1:length(fullname_avg_reordered));
    xticklabels(name_avg_reordered);
    yticklabels(fullname_avg_reordered);
    xtickangle(90);  
    caxis([0 3e4]);

else
    fprintf('No subjects were processed. No connectomes were averaged.\n');
end

