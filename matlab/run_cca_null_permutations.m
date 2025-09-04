function run_cca_null_permutations(X_discovery, Y_discovery, Z_discovery, abbrev_LH, filtGeneInfo, options)
% Runs the full null permutation pipeline for multiview feature removal.
% This version permutes the X matrix
%
% SYNTAX:
%   run_cca_null_permutations(X_d, Y_d, Z_d, Y_labels, Z_labels, options)
%
% INPUTS:
%   X_discovery, Y_discovery, Z_discovery - Discovery data matrices (subjects x features).
%   abbrev_LH, filtGeneInfo              - Cell arrays with feature labels for Y and Z.
%   options                            - A struct with analysis parameters:
%       .mode           (char)   - 'FixGene_PruneNetwork' or 'FixNetwork_PruneGene'.
%       .initial_indices_Y (vec) - Optional: Initial indices to use for Y features.
%       .initial_indices_Z (vec) - Optional: Initial indices to use for Z features.
%       .folds          (scalar) - Number of cross-validation folds (e.g., 5).
%       .lambda         (scalar) - Regularization parameter for CCA (e.g., 100).
%       .L              (scalar) - Number of logarithmic removal steps (e.g., 300).
%       .n_perms        (scalar) - Number of permutations to run (e.g., 100).
%       .results_dir    (char)   - Path to the directory where null results will be saved.
%   author:   Neda Sardaripour Feb - 2025

arguments
    X_discovery; Y_discovery; Z_discovery; abbrev_LH; filtGeneInfo;
    options.mode {mustBeMember(options.mode, {'PruneBoth', 'FixGene_PruneNetwork', 'FixNetwork_PruneGene'})} = 'PruneBoth';
    options.initial_indices_Y = [];
    options.initial_indices_Z = [];
    options.folds (1,1) double = 5;
    options.lambda (1,1) double = 100;
    options.L (1,1) double = 300;
    options.n_perms (1,1) double = 100;
    options.results_dir (1,1) string;
end

% === 1. Setup: Apply Initial Subsetting and Create Directory ===
if ~exist(options.results_dir, 'dir')
    mkdir(options.results_dir);
    fprintf('Created directory for null results: %s\n', options.results_dir);
end

if ~isempty(options.initial_indices_Y)
    Y_discovery = Y_discovery(:, options.initial_indices_Y);
    abbrev_LH = abbrev_LH(options.initial_indices_Y);
    fprintf('Null Run: Started with a subset of %d Y (network) features.\n', size(Y_discovery, 2));
end
if ~isempty(options.initial_indices_Z)
    Z_discovery = Z_discovery(:, options.initial_indices_Z);
    filtGeneInfo = filtGeneInfo(options.initial_indices_Z, :);
    fprintf('Null Run: Started with a subset of %d Z (gene) features.\n', size(Z_discovery, 2));
end


L_sched = options.L;
total_Y = size(Y_discovery, 2);
total_Z = size(Z_discovery, 2);
rem_Y_base = unique(round(logspace(log10(total_Y), log10(1), L_sched)));
rem_Z_base = unique(round(logspace(log10(total_Z), log10(1), L_sched)));
rem_Y_base = fliplr(rem_Y_base(:)');
rem_Z_base = fliplr(rem_Z_base(:)');
L_eff = min(length(rem_Y_base), length(rem_Z_base));

switch options.mode
    case 'FixGene_PruneNetwork'
        rem_Z = repmat(total_Z, L_eff, 1);
        rem_Y = rem_Y_base(1:L_eff)';
        disp('Null Mode: Fixing Genes (Z), pruning Networks (Y).');

    case 'FixNetwork_PruneGene'
        L_eff = length(rem_Z_base);
        rem_Y = repmat(total_Y, L_eff, 1);
        rem_Z = rem_Z_base(1:L_eff)';
        disp('Null Mode: Fixing Networks (Y), pruning Genes (Z).');

    case 'PruneBoth'
        rem_Y = rem_Y_base(1:L_eff)';
        rem_Z = rem_Z_base(1:L_eff)';
        disp('Null Mode: Pruning both Network (Y) and Gene (Z) features.');
end


% === paralel peroces ===
if isempty(gcp('nocreate')); parpool(16); else; disp('Parallel pool already running.'); end

parfor p = 1:options.n_perms
    fprintf('Starting Permutation %d/%d...\n', p, options.n_perms);

    n_subj = size(X_discovery, 1);
    perm_indices_global = randperm(n_subj);
    X_discovery_permuted = X_discovery(perm_indices_global, :);

    % Run K-fold cross-validation ON the permuted X data and original Y/Z
    [X_std_train_perm_p, Y_std_train_p, Z_std_train_p, ...
        X_std_eval_perm_p, Y_std_eval_p, Z_std_eval_p] = cross_validation(...
        X_discovery_permuted, Y_discovery, Z_discovery, 'folds', options.folds);

    for fold = 1:options.folds

        output_filename = fullfile(options.results_dir, sprintf('null_perm%03d_fold%d.mat', p, fold));
        if exist(output_filename, 'file')
            fprintf('Skipping perm %d, fold %d: Result file already exists.\n', p, fold);
            continue;
        end


        % Get data for the current fold with permuted X
        X_fold_train_permuted = X_std_train_perm_p{fold};
        Y_fold_train = Y_std_train_p{fold};
        Z_fold_train = Z_std_train_p{fold};
        X_fold_eval_permuted = X_std_eval_perm_p{fold};
        Y_fold_eval = Y_std_eval_p{fold};
        Z_fold_eval = Z_std_eval_p{fold};


        % >>> ROBUSTNESS CHECK <<<
        low_var_threshold = 1e-6;
        variance_in_fold_Z = var(Z_fold_train, 0, 1);
        bad_features_in_fold_Z = find(variance_in_fold_Z <= low_var_threshold);

        if ~isempty(bad_features_in_fold_Z)
            fprintf('Perm %d, Fold %d: Found %d features with no variance in this Z training fold. Excluding them.\n', ...
                p, fold, numel(bad_features_in_fold_Z));
        end

        variance_in_fold_Y = var(Y_fold_train, 0, 1);
        bad_features_in_fold_Y = find(variance_in_fold_Y <= low_var_threshold);
        if ~isempty(bad_features_in_fold_Y)
            fprintf('Perm %d, Fold %d: Found %d features with no variance in this Y training fold. Excluding them.\n', ...
                p, fold, numel(bad_features_in_fold_Y));
        end
        % >>> <<<


        % Initialize masks and storage for this fold
        mask_Y = true(size(Y_fold_train, 2), 1);
        mask_Z = true(size(Z_fold_train, 2), 1);
        if ~isempty(bad_features_in_fold_Y)
            mask_Y(bad_features_in_fold_Y) = false;
        end
        if ~isempty(bad_features_in_fold_Z)
            mask_Z(bad_features_in_fold_Z) = false;
        end


        fold_results = struct();
        fold_results.R_UV_train = zeros(L_eff, 1);
        fold_results.R_UW_train = zeros(L_eff, 1);
        fold_results.R_VW_train = zeros(L_eff, 1);
        fold_results.R_UV_eval = zeros(L_eff, 1);
        fold_results.R_UW_eval = zeros(L_eff, 1);
        fold_results.R_VW_eval = zeros(L_eff, 1);
        fold_results.feature_indices_Y = cell(L_eff, 1);
        fold_results.feature_indices_Z = cell(L_eff, 1);

        for step = 1:L_eff
            ix_mask_Y = find(mask_Y);
            ix_mask_Z = find(mask_Z);

            fold_results.feature_indices_Y{step} = ix_mask_Y;
            fold_results.feature_indices_Z{step} = ix_mask_Z;

            % Run CCA with permuted X train data
            [A_l, B_l, C_l, U_l, V_l, W_l, ~] = cca_multiview_lite_nonneg_ridge(...
                X_fold_train_permuted, Y_fold_train(:, ix_mask_Y), Z_fold_train(:, ix_mask_Z), ...
                'verbose', false, 'tolerance', 1e-1, 'maxiter', 10, 'lambda', options.lambda);


            if any(isnan(C_l))
                num_nan_weights = sum(isnan(C_l));
                fprintf('!!! WARNING - Perm %d, Fold %d, Step %d: Found %d NaN weights in C_l!\n', p, fold, step, num_nan_weights);
            end

            % --- Store correlations ---
            fold_results.R_UV_train(step) = corr(U_l(:,1), V_l(:,1));
            fold_results.R_UW_train(step) = corr(U_l(:,1), W_l(:,1));
            fold_results.R_VW_train(step) = corr(V_l(:,1), W_l(:,1));

            U_eval = X_fold_eval_permuted * A_l;
            V_eval = Y_fold_eval(:, ix_mask_Y) * B_l;
            W_eval = Z_fold_eval(:, ix_mask_Z) * C_l;

            fold_results.R_UV_eval(step) = corr(U_eval(:,1), V_eval(:,1));
            fold_results.R_UW_eval(step) = corr(U_eval(:,1), W_eval(:,1));
            fold_results.R_VW_eval(step) = corr(V_eval(:,1), W_eval(:,1));

            % Feature removal for the next step
            if step < L_eff
                current_num_Y = length(ix_mask_Y);
                current_num_Z = length(ix_mask_Z);
                remove_Y = current_num_Y - rem_Y(step + 1);
                remove_Z = current_num_Z - rem_Z(step + 1);
                
                % Prune Y Features with Robust Random Tie-Breaking
                if remove_Y > 0
                    weights_Y = abs(B_l(:,1));
                    
                    % Find all features with zero weight
                    zero_weight_indices = find(weights_Y == 0);
                    num_zeros = length(zero_weight_indices);

                    if num_zeros > remove_Y
                        % --- Case 1: More zeros than we need to remove ---
                        % Randomly choose which zero-weight features to remove.
                        shuffled_zero_indices = zero_weight_indices(randperm(num_zeros));
                        indices_to_remove = shuffled_zero_indices(1:remove_Y);
                        
                    else
                        % --- Case 2: Fewer (or equal) zeros than we need to remove ---
                        % Remove all zeros plus the smallest non-zero weighted features.
                        indices_to_remove = zero_weight_indices;
                        
                        remaining_to_remove = remove_Y - num_zeros;
                        
                        if remaining_to_remove > 0
                            non_zero_indices = find(weights_Y > 0);
                            non_zero_weights = weights_Y(non_zero_indices);
                            
                            [~, smallest_nonzero_local_idx] = mink(non_zero_weights, remaining_to_remove);
                            
                            indices_to_remove = [indices_to_remove; non_zero_indices(smallest_nonzero_local_idx)];
                        end
                    end
                    
                    % Apply the mask using the fairly chosen indices.
                    mask_Y(ix_mask_Y(indices_to_remove)) = false;
                end

                % --- Prune Z Features with Robust Random Tie-Breaking ---
                if remove_Z > 0
                    weights_Z = abs(C_l(:,1));

                    % Find all features with zero weight
                    zero_weight_indices = find(weights_Z == 0);
                    num_zeros = length(zero_weight_indices);

                    if num_zeros > remove_Z
                        % --- Case 1: More zeros than we need to remove ---
                        % Randomly choose which zero-weight features to remove to break the tie.
                        shuffled_zero_indices = zero_weight_indices(randperm(num_zeros));
                        indices_to_remove = shuffled_zero_indices(1:remove_Z);

                    else
                        % --- Case 2: Fewer (or equal) zeros than we need to remove ---
                        % Remove all zero-weight features plus the smallest non-zero ones.
                        indices_to_remove = zero_weight_indices;

                        % Calculate how many more we need to remove from the non-zero group.
                        remaining_to_remove = remove_Z - num_zeros;

                        if remaining_to_remove > 0
                            non_zero_indices = find(weights_Z > 0);
                            non_zero_weights = weights_Z(non_zero_indices);

                            % Use mink on the non-zero weights only.
                            [~, smallest_nonzero_local_idx] = mink(non_zero_weights, remaining_to_remove);

                            % Get the original indices of these non-zero weights and add them to our list.
                            indices_to_remove = [indices_to_remove; non_zero_indices(smallest_nonzero_local_idx)];
                        end
                    end

                    % Apply the mask using the fairly chosen indices.
                    % 'indices_to_remove' are local to the current subset of features (ix_mask_Z).
                    mask_Z(ix_mask_Z(indices_to_remove)) = false;
                end
            end

        end 

        fold_results.perm_index = p;
        fold_results.fold = fold;
        fold_results.lambda_value = options.lambda;
        fold_results.perm_indices_global_X = perm_indices_global;
        fold_results.feature_names_Y = abbrev_LH;
        fold_results.feature_names_Z = filtGeneInfo;

        output_filename = fullfile(options.results_dir, sprintf('null_perm%03d_fold%d.mat', p, fold));
        parsave(output_filename, fold_results);

    end 
end

fprintf('All %d permutations complete for mode: %s.\n', options.n_perms, options.mode);
delete(gcp('nocreate'));
end