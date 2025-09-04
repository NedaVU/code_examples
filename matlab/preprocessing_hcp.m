function preprocessing_hcp(flag)

if exist('flag', 'var')
    if strcmpi(flag, 'hoacer')
        flag = 1;
    else
        error('unknown flag')
    end
else
    flag = 0;
end

% get paths to input and output
path_hickory = '/nfs/HCP/data';
path_accre_data = '/data/rubinov_lab/datasets/hcp/data/';
path_accre_parc = '/data/rubinov_lab/datasets/human_parcellations/';

% get subject metadata
hdl = load([...
    '/data/rubinov_lab/datasets/hcp/hcp_prepro/fetch/', ...
    'metadata/unrestricted_mrubinov_4_24_2019_15_25_31']);
metadata = struct('Subject', hdl.data.Subject, 'QC_Issue', hdl.data.QC_Issue);

% get scans of interest
scans = table([], [], 'variablenames', {'Name', 'TR'});
scans = [scans;
    {'rfMRI_REST1_LR', 0.75}; {'rfMRI_REST1_RL', 0.75};
    {'rfMRI_REST2_LR', 0.75}; {'rfMRI_REST2_RL', 0.75}];

% get subject directories
[~, dsubj] = system('ssh $USER@hickory.accre.vanderbilt.edu ls /nfs/HCP/data');
dsubj = strsplit(dsubj, '\n');
dsubj = dsubj(~cellfun(@isempty, dsubj));

%%

addpath /data/rubinov_lab/bin/fieldtrip-20190419
addpath /data/rubinov_lab/bin/fieldtrip-20190419/fileio
addpath /data/rubinov_lab/bin/fieldtrip-20190419/utilities

parc = {};
pmax = {};

%schaefer parcellations
num = cellfun(@num2str, num2cell([400 100 1000]), 'uniformoutput', false);
ix = [1, 3+(1:numel(num)-1)];
for i = 1:numel(num)
    cift = ft_read_cifti([path_accre_parc ...
        'raw/Schaeffer_Yeo_2018/Parcellations/HCP/fslr32k/cifti/' ...
        'Schaefer2018_' num{i} 'Parcels_17Networks_order.dlabel.nii']);
    parc{ix(i)} = [ ...
        cift.parcels(cift.brainstructure==1);
        cift.parcels(cift.brainstructure==2)];
    pmax{ix(i)} = max(max(parc{ix(i)}));
end

% mshbm hard constraints
parc{2} = load(fullfile(path_accre_parc, 'HCP_s1200_755sub_400parcel_cMSHBM_parcellation'));
pmax{2} = max(max([parc{2}.lh_labels_755sub; parc{2}.rh_labels_755sub]));

% mshbm soft constraints
parc{3} = load(fullfile(path_accre_parc, 'HCP_s1200_755sub_400parcel_gMSHBM_parcellation'));
pmax{3} = max(max([parc{3}.lh_labels_755sub; parc{3}.rh_labels_755sub]));

% override previous values
if flag
    % harvard oxford parcellation
    hdl = load(fullfile(path_accre_parc, 'hoacer.mat'));
    parc = [cell(size(parc)) {hdl.parc(:)}];
    pmax = [cell(size(pmax)) {max(hdl.parc(:))}];
end

% loop over subjects
parpool(16)
parfor i = 1:length(dsubj)
    % get subject name and index
    subj_i = dsubj{i};
    disp(subj_i);
    
    % open file for writing
    warning off MATLAB:DELETE:FileNotFound
    filename = fullfile(path_accre_data, subj_i, 'processed.mat');
    if flag
        hdl = matfile(filename, 'writable', true);
    else
        delete(filename)
        hdl = matfile(filename);
        hdl.scans = scans;
        hdl.errors = cell(height(scans), 1);
        hdl.warnings = cell(height(scans), 1);
        hdl.qc = metadata.QC_Issue(metadata.Subject==str2num(subj_i));
    end
    
    regressors = cell(height(scans), 1);
    V_clean = cell(height(scans), 1);
    Vp_clean = cell(height(scans), numel(parc));
    for h = 1:height(scans)
        % check for quality control
        if ~isundefined(hdl.qc)
            hdl.errors(h, 1) = {'qc issue'};
            continue
        end
        
        scan_h = scans.Name{h};
        path2scan = fullfile(path_hickory, subj_i, 'MNINonLinear', 'Results', scan_h);
        
        % get regression data names
        rnams = {
            'Movement_Regressors', 'Movement';
            [scan_h '_CSF'], 'CSF';
            [scan_h '_WM'], 'WM';
            'Movement_RelativeRMS', 'Movt_RRMS'};
        
        % load and store regression data
        rdata = struct();
        for r = 1:size(rnams, 1)
            rdata.(rnams{r, 2}) = load_from_hickory(@dlmread, path2scan, [rnams{r, 1} '.txt']);
        end
        regressors{h} = rdata;
        
        % check regressors exist
        if any(structfun(@isempty, rdata))
            hdl.errors(h, 1) = {'no regressors'};
            continue
        end
        
        % check for high motion
        if max(rdata.Movt_RRMS) > 0.2
            hdl.warnings(h, 1) = {['max(Movt_RRMS): ' num2str(max(rdata.Movt_RRMS))]};
        else
            hdl.warnings(h, 1) = {'no warnings'};
        end
        
        %#ok<*AGROW> make regressors for model
        regr = rdata.Movement(:, 1:6);                      % motion
        regr = [regr [zeros(1, 6); regr(1:end-1,:)]];       % shifted
        regr = [regr rdata.CSF rdata.WM];                   % CSF, WM
        
        % get timeseries and brain mask
        if ~flag
            file_name = [scan_h '_Atlas_MSMAll_hp2000_clean.dtseries.nii'];
            cift = load_from_hickory(@ft_read_cifti, path2scan, file_name);
            if isempty(cift)
                hdl.errors(h, 1) = {'no data'};
                continue
            end
            V = [cift.dtseries(cift.brainstructure==1, :);
                cift.dtseries(cift.brainstructure==2, :)];
            [n, t] = size(V);
        else
            file_name = [scan_h '_hp2000_clean.nii.gz'];
            V = load_from_hickory(@niftiread, path2scan, file_name);
            if isempty(V)
                continue
            end
            t = size(V, 4);
            V = double(reshape(V, [], t));
        end
        
        % make filter
        if ~isequal(t, 1200)
            hdl.errors(h, 1) = {'t ~= 1200'};
            continue
        end
        nyquist = (1 / scans.TR(h)) / 2;
        filt_kernel = fir1(ceil(t/6)*2-1, [0.01 nyquist-eps]/nyquist);
        
        % loop over parcellations
        for g = 1:numel(parc)
            if isstruct(parc{g})
                ix = find(contains(parc{g}.subject_list, subj_i));
                parc_g = [ ...
                    parc{g}.lh_labels_755sub(:, ix);
                    parc{g}.rh_labels_755sub(:, ix)];
            else
                parc_g = parc{g}(:);
            end
            if isempty(parc_g)
                continue
            end
            
            % get clean parcels
            Vp_clean{h, g} = nan(pmax{g}, t);
            for u = 1:pmax{g}
                vp1 = nanmean(V(parc_g==u, :), 1);
                Vp_clean{h, g}(u, :) = clean(vp1, regr, filt_kernel);
            end
            Vp_clean{h, g} = single(Vp_clean{h, g});
        end
        
        if ~flag
            % get clean voxels
            V_clean{h} = nan(n, t);
            for u = 1:n
                v1 = V(u, :);
                V_clean{h}(u, :) = clean(v1, regr, filt_kernel);
            end
            V_clean{h} = single(V_clean{h});
        end
        
        hdl.errors(h, 1) = {'no error'};
    end
    
    if flag
        hdl.Vp_clean(:, numel(parc)) = Vp_clean(:, numel(parc));
    else
        hdl.V_clean = V_clean;
        hdl.Vp_clean = Vp_clean;
        hdl.regressors = regressors;
    end
end

end

function v = clean(v, regr, filt_kernel)

if all(isfinite(v))
    v = v(:);
    m = mean(v);
    v = v - regr * (regr \ v);
    v = filtfilt(filt_kernel, 1, v);
    v = v - mean(v) + m;
end

end

function data = load_from_hickory(load_function, pth, nam)

hickory = '$USER@hickory.accre.vanderbilt.edu';
filename_hickory = fullfile(pth, nam);
filename_accre = [tempname '_' nam];
[flag, ~] = system(['scp ' hickory ':' filename_hickory ' ' filename_accre]);
if flag
    data = [];
    return;
end

data = load_function(filename_accre);
delete(filename_accre)

end