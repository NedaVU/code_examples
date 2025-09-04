function visualize_heatmap_with_clusters(B_weights, ix_mask, abbreviations, matrix_size, title_text)
    % VISUALIZE_HEATMAP_WITH_CLUSTERS - Visualize a heatmap with Louvain community detection applied.
    %
    % Inputs:
    %   B_weights     - Vector of weights to be visualized (length must match length of ix_mask).
    %   ix_mask       - Indices of the weights in the upper triangular matrix.
    %   abbreviations - Cell array of region abbreviations (size must match matrix_size).
    %   matrix_size   - Size of the square matrix (e.g., 42 for a 42x42 matrix).
    %   title_text    - Title for the heatmap plot (string).

    % Ensure inputs are valid
    if length(B_weights) ~= length(ix_mask)
        error('Length of B_weights must match the length of ix_mask.');
    end
    if length(abbreviations) ~= matrix_size
        error('Number of abbreviations must match matrix_size.');
    end


    triu_indices = find(triu(ones(matrix_size))); % Indices of upper triangular matrix (linear indices)
    upper_triangle_weights = nan(length(triu_indices), 1); % Initialize weights with NaN
    upper_triangle_weights(ix_mask) = B_weights; % Map B_weights to specified indices in ix_mask

    % Create a square matrix from the upper triangular weights
    connectome_matrix = nan(matrix_size, matrix_size);
    connectome_matrix(triu_indices) = upper_triangle_weights;
    for i = 1:matrix_size
        for j = i+1:matrix_size
            connectome_matrix(j, i) = connectome_matrix(i, j); % Mirror upper to lower
        end
    end

    % Apply Louvain Community Detection
    adjacency_matrix = abs(connectome_matrix); % Use absolute values for community detection
    adjacency_matrix(isnan(adjacency_matrix)) = 0; % Replace NaNs with zeros
    [communities, ~] = community_louvain_mex(adjacency_matrix); % Use Louvain method

    % Reorder the matrix based on communities
    [~, sort_idx] = sort(communities); % Sort nodes by community
    clustered_matrix = connectome_matrix(sort_idx, sort_idx); % Reorder matrix
    clustered_abbreviations = abbreviations(sort_idx); % Reorder labels


    % Identify boundaries for communities
    partition_boundaries = find(diff(communities(sort_idx)) ~= 0);
    partition_boundaries = [0; partition_boundaries; matrix_size]; % Include start and end



    figure('Color', 'white'); 
    subplot(1, 2, 1);
    h1 = heatmap(abbreviations, abbreviations, connectome_matrix, ...
                 'Colormap', jet, 'ColorLimits', [-max(abs(B_weights)), max(abs(B_weights))]);
    h1.Title = ['Original ' title_text];
    h1.XLabel = 'Brain Regions';
    h1.YLabel = 'Brain Regions';
    h1.FontSize = 6;
    h1.TickLabelInterpreter = 'none';
    subplot(1, 2, 2); 
    h2 = heatmap(clustered_abbreviations, clustered_abbreviations, clustered_matrix, ...
                 'Colormap', jet, 'ColorLimits', [-max(abs(B_weights)), max(abs(B_weights))]);
    h2.Title = ['Clustered ' title_text];
    h2.XLabel = 'Brain Regions';
    h2.YLabel = 'Brain Regions';
    h2.FontSize = 8;
    h2.TickLabelInterpreter = 'none';
    grid on;

    num_colors = 256;
    midpoint = round(num_colors / 2);
    blue_to_gray = [linspace(0, 235/255, midpoint)', linspace(0, 236/255, midpoint)', linspace(1, 240/255, midpoint)'];
    red_to_yellow = flipud(hot(midpoint));  % flip to get dark red at top
    cmap_custom = [blue_to_gray; red_to_yellow];


    figure('Color', 'white');
    imagesc(clustered_matrix);
    colormap(gca, cmap_custom);
    colorbar;

    max_abs_val = max(abs(clustered_matrix(:)), [], 'omitnan');
    if max_abs_val > 0
        caxis([-max_abs_val, max_abs_val]);
    end

    title(['Clustered ' title_text], 'FontSize', 14, 'FontWeight', 'bold');
    xlabel('Brain Regions', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Brain Regions', 'FontSize', 12, 'FontWeight', 'bold');
    xticks(1:matrix_size);
    yticks(1:matrix_size);
    xticklabels(clustered_abbreviations);
    yticklabels(clustered_abbreviations);
    xtickangle(90);
    set(gca, 'TickLabelInterpreter', 'none');
    set(gca, 'FontSize', 6);

    hold on;
    for i = 1:length(partition_boundaries)-1
        start_idx = partition_boundaries(i) + 0.5;
        end_idx = partition_boundaries(i+1) + 0.5;
        rectangle('Position', [start_idx, start_idx, end_idx-start_idx, end_idx-start_idx], ...
                  'EdgeColor', 'white', 'LineWidth', 2);
    end
    hold off;
%     cmap_custom = hot(256);
%     gray_value = [235/255, 236/255, 240/255];
%     cmap_custom(129,:) = gray_value;  % Use midpoint of colormap for 0
% 
%     % Plot the clustered heatmap
%     figure('Color', 'white');
%     imagesc(clustered_matrix); % Plot heatmap
%     colormap(gca, cmap_custom); % Use a heatmap colormap
%     colorbar;
%     
%     title(['Clustered ' title_text], 'FontSize', 14, 'FontWeight', 'bold');
%     xlabel('Brain Regions', 'FontSize', 10, 'FontWeight', 'bold');
%     ylabel('Brain Regions', 'FontSize', 10, 'FontWeight', 'bold');
%     xticks(1:matrix_size);
%     yticks(1:matrix_size);
%     xticklabels(clustered_abbreviations);
%     yticklabels(clustered_abbreviations);
%     xtickangle(90);
%     set(gca, 'TickLabelInterpreter', 'none');  % Prevent subscript interpretation
%     % Reduce only tick label font size, not title or colorbar
%     ax = gca;
%     ax.FontSize = 6;
% 
%     % Add borders around each community
%     hold on;
%     for i = 1:length(partition_boundaries)-1
%         start_idx = partition_boundaries(i) + 0.5;
%         end_idx = partition_boundaries(i+1) + 0.5;
% 
%         % Draw rectangles for each community
%         rectangle('Position', [start_idx, start_idx, end_idx-start_idx, end_idx-start_idx], ...
%             'EdgeColor', 'White', 'LineWidth', 2, 'LineStyle', '-');
%     end
%     hold off;
end
