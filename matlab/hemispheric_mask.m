function [LHFeatureData, RHFeatureData] = hemispheric_mask(conn_matrix, field_id)
% HEMISPHERIC_MASK Extracts left and right hemisphere connectivity features separately.
%
%   [LHFeatureData, RHFeatureData] = hemispheric_mask(conn_matrix, field_id)
%
%   This function processes a subject's whole connectivity matrix by first loading parcel
%   labels via load_labels_by_field_id. It then creates separate masks for the left hemisphere (LH)
%   and right hemisphere (RH) based on the labels. For each hemisphere, the function:
%       1. Extracts the submatrix corresponding to that hemisphere.
%       2. Vectorizes the upper-triangular part (including the main diagonal) of the submatrix.
%       3. Generates descriptive label pairs for the upper-triangular elements.
%       4. Computes the average connectivity value for the hemisphere.
%
%   INPUTS:
%       conn_matrix - A square connectivity matrix (NxN) representing streamline counts.
%       field_id    - A string or numeric identifier used to load parcel labels via load_labels_by_field_id.
%
%   OUTPUTS:
%       LHFeatureData - A structure with fields:
%           .features       - Vectorized upper-triangular connectivity values for the left hemisphere.
%           .feature_labels - Corresponding label pairs for each feature.
%           .average        - Average connectivity value for the left hemisphere.
%
%       RHFeatureData - A structure with the same fields for the right hemisphere.
%
%   USAGE:
%       [LHFeatureData, RHFeatureData] = hemispheric_mask(conn_matrix, '31024');
%

    % -------------------------
    % 1) Load Labels
    % -------------------------
    [labels, title_str] = load_labels_by_field_id(field_id);
    
    % -------------------------
    % 2) Identify LH and RH Indices
    % -------------------------
    % Assume labels follow the pattern '7Networks_LH_...' or '7Networks_RH_...'
    LH_idx = [];
    RH_idx = [];
    for i = 1:length(labels)
        lbl = labels{i};
        % For cortical regions that follow the "7Networks_" pattern
        if startsWith(lbl, '7Networks_')
            parts = strsplit(lbl, '_');
            if numel(parts) >= 2
                if strcmp(parts{2}, 'LH')
                    LH_idx(end+1) = i;
                elseif strcmp(parts{2}, 'RH')
                    RH_idx(end+1) = i;
                end
            end
        else
            % For subcortical regions, assume they include '-lh' or '-rh' (in lower-case)
            if contains(lower(lbl), '-lh')
                LH_idx(end+1) = i;
            elseif contains(lower(lbl), '-rh')
                RH_idx(end+1) = i;
            end
        end
    end

    
    % -------------------------
    % 3) Extract Submatrices and Clean Labels
    % -------------------------
    LH_conn = conn_matrix(LH_idx, LH_idx);
    RH_conn = conn_matrix(RH_idx, RH_idx);
    
    LH_labels = labels(LH_idx);
    RH_labels = labels(RH_idx);
    
    % Remove "7Networks_" prefix
    LH_clean_labels = cellfun(@(x) strrep(x, '7Networks_', ''), LH_labels, 'UniformOutput', false);
    RH_clean_labels = cellfun(@(x) strrep(x, '7Networks_', ''), RH_labels, 'UniformOutput', false);
    
    % Save cleaned LH region labels to a text file
    lh_label_filename = sprintf('LH_labels_field_%s.txt', string(field_id));
    fid = fopen(lh_label_filename, 'w');
    for i = 1:length(LH_clean_labels)
        fprintf(fid, '%s\n', LH_clean_labels{i});
    end
    fclose(fid);

    rh_label_filename = sprintf('RH_labels_field_%s.txt', string(field_id));
    fid = fopen(rh_label_filename, 'w');
    for i = 1:length(RH_clean_labels)
        fprintf(fid, '%s\n', RH_clean_labels{i});
    end
    fclose(fid);


    % -------------------------
    % 4) Extract Upper-Triangle Features for LH
    % -------------------------
    LH_mask = triu(true(size(LH_conn)), 0);  % Logical mask for upper triangle (including diagonal)
    LH_features = LH_conn(LH_mask);            % Vectorized connectivity values
    
    % Generate label pairs for LH
    nLH = size(LH_conn, 1);
    [row_idx_LH, col_idx_LH] = find(triu(ones(nLH), 0));
    LH_labelPairs = cell(length(row_idx_LH), 1);
    for k = 1:length(row_idx_LH)
        LH_labelPairs{k} = sprintf('%s - %s', LH_clean_labels{row_idx_LH(k)}, LH_clean_labels{col_idx_LH(k)});
    end
    
    LH_avg = mean(LH_features, 'omitnan');
    
    % Package into structure
    LHFeatureData.features = LH_features;
    LHFeatureData.feature_labels = LH_labelPairs;
    LHFeatureData.average = LH_avg;
    
    % -------------------------
    % 5) Extract Upper-Triangle Features for RH
    % -------------------------
    RH_mask = triu(true(size(RH_conn)), 0);
    RH_features = RH_conn(RH_mask);
    
    % Generate label pairs for RH
    nRH = size(RH_conn, 1);
    [row_idx_RH, col_idx_RH] = find(triu(ones(nRH), 0));
    RH_labelPairs = cell(length(row_idx_RH), 1);
    for k = 1:length(row_idx_RH)
        RH_labelPairs{k} = sprintf('%s - %s', RH_clean_labels{row_idx_RH(k)}, RH_clean_labels{col_idx_RH(k)});
    end
    
    RH_avg = mean(RH_features, 'omitnan');
    
    % Package into structure
    RHFeatureData.features = RH_features;
    RHFeatureData.feature_labels = RH_labelPairs;
    RHFeatureData.average = RH_avg;

    % -------------------------
    % 6) Visualization
    % -------------------------
    % Display a figure with two panels: one for LH and one for RH connectivity submatrices.
    figure('Name', 'Hemispheric Connectivity','Units','normalized','Position',[0.1, 0.2, 0.8, 0.4]);
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Left Hemisphere Connectivity Submatrix
    nexttile;
    imagesc(LH_conn);
    title('Left Hemisphere Connectivity','FontSize',12);
    set(gca, 'XTick', 1:length(LH_clean_labels), 'XTickLabel', LH_clean_labels, ...
             'YTick', 1:length(LH_clean_labels), 'YTickLabel', LH_clean_labels, ...
             'TickLabelInterpreter','none');
    colormap(gca, hot);
    colorbar;

    % Right Hemisphere Connectivity Submatrix
    nexttile;
    imagesc(RH_conn);
    title('Right Hemisphere Connectivity','FontSize',12);
    set(gca, 'XTick', 1:length(RH_clean_labels), 'XTickLabel', RH_clean_labels, ...
             'YTick', 1:length(RH_clean_labels), 'YTickLabel', RH_clean_labels, ...
             'TickLabelInterpreter','none');
    colormap(gca, hot);
    colorbar;

    % -------------------------
    % 6) Visualization for Left Hemisphere
    % -------------------------
    % Create a binary mask for LH (same size as conn_matrix)
    mask_for_LH = zeros(size(conn_matrix));
    mask_for_LH(LH_idx, LH_idx) = 1;
    masked_conn_LH = mask_for_LH .* conn_matrix;

    % Set up custom colormap based on hot with light gray at the lowest value
    cmap_custom = hot(256);
    gray_value = [235/255, 236/255, 240/255]; % #EBECEF
    cmap_custom(1,:) = gray_value;

    figure('Name','Left Hemisphere Visualizations','Units','normalized','Position',[0.05 0.5 0.9 0.35]);
    % (1) Binary Mask
    subplot(1,3,1);
    imagesc(mask_for_LH);
    title('LH Binary Mask','FontSize',10);
    colormap(gca, 'gray'); 
    colorbar;

    % (2) Masked Connectivity Matrix
    subplot(1,3,2);
    imagesc(masked_conn_LH);
    title('LH Masked Connectivity','FontSize',10);
    colormap(gca, cmap_custom);
    colorbar;
    max_val_LH = max(masked_conn_LH(:));
    if max_val_LH > 0
        caxis([0, max_val_LH]);
    end

    % (3) LH Submatrix
    subplot(1,3,3);
    imagesc(LH_conn);
    title('LH Submatrix','FontSize',10);
    set(gca, 'XTick', 1:length(LH_clean_labels), 'XTickLabel', LH_clean_labels, ...
             'YTick', 1:length(LH_clean_labels), 'YTickLabel', LH_clean_labels, ...
             'TickLabelInterpreter','none');
    colormap(gca, cmap_custom);
    colorbar;
    max_val_subLH = max(LH_conn(:));
    if max_val_subLH > 0
        caxis([0, max_val_subLH]);
    end

    % -------------------------
    % 7) Visualization for Right Hemisphere
    % -------------------------
    mask_for_RH = zeros(size(conn_matrix));
    mask_for_RH(RH_idx, RH_idx) = 1;
    masked_conn_RH = mask_for_RH .* conn_matrix;

    figure('Name','Right Hemisphere Visualizations','Units','normalized','Position',[0.05 0.1 0.9 0.35]);
    % (1) Binary Mask
    subplot(1,3,1);
    imagesc(mask_for_RH);
    title('RH Binary Mask','FontSize',10);
    colormap(gca, 'gray'); 
    colorbar;

    % (2) Masked Connectivity Matrix
    subplot(1,3,2);
    imagesc(masked_conn_RH);
    title('RH Masked Connectivity','FontSize',10);
    colormap(gca, cmap_custom);
    colorbar;
    max_val_RH = max(masked_conn_RH(:));
    if max_val_RH > 0
        caxis([0, max_val_RH]);
    end

    % (3) RH Submatrix
    subplot(1,3,3);
    imagesc(RH_conn);
    title('RH Submatrix','FontSize',10);
    set(gca, 'XTick', 1:length(RH_clean_labels), 'XTickLabel', RH_clean_labels, ...
             'YTick', 1:length(RH_clean_labels), 'YTickLabel', RH_clean_labels, ...
             'TickLabelInterpreter','none');
    colormap(gca, cmap_custom);
    colorbar;
    max_val_subRH = max(RH_conn(:));
    if max_val_subRH > 0
        caxis([0, max_val_subRH]);
    end

end
