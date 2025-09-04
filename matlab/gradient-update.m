% updated on 1, Feb 2022
% Diffusion embedding scrpit for HCP dataset --> group average
% first parcllated all voxels then calculated gradient for a [115,115]

% W: preproccesed clean timeseries for all voxels
% This script call >> diffusion_embedding.m function located at : "cd /data1/rubinov_lab/Neda/mika"

% final result:
%cd /data1/rubinov_lab/Neda/Gradient      %'Gradient_allsubjs_avg.mat  &   _vol.mat'
%------------------------------------------------------------------------------------------------

timeseries_path = '/data1/rubinov_lab/brain_genomics/data_HCP/hoacer_sn_hth_voxels';
% subj_fMRI_dir = dir(fullfile(timeseries_path));
% names = string({subj_fMRI_dir.name})';
% subjs = names(3:end-1);

% get file info of valid subject timeseries 
ts_order = '/data1/rubinov_lab/brain_genomics/analyses_HCP/DATA_OUTPUT/subj_samp_assoc_order.hdf5';%890
subjs = h5read(ts_order, '/subjects');


%loading mask for nonzero voxels
mask = load(fullfile('/data1/rubinov_lab/brain_genomics/data_HCP/2021_hoacer_sn_hth_voxels/','mask.mat')).mask(:);
mask_ind = find(mask);

% number of scans in HCP
scans=4;

% load parcellation
parc_file = load('/data1/rubinov_lab/brain_genomics/data_HCP/2021_hoacer_sn_hth/parcellation.mat');
parc = parc_file.parc;
parc = parc(:);
parc_label = parc_file.name;
lh_lables = [1:48];
rh_lables= [49:96];
subcort_lables= [97:115];

%get index for lh, rh, subcortical regions

idx_left = false(size(parc));
for i=1:48
    idx_left = idx_left | (parc == i);
end

idx_right = false(size(parc));
for i=49:96
    idx_right = idx_right | (parc == i);
end

idx_subcort = false(size(parc));
for i=97:115
    idx_subcort = idx_subcort | (parc == i);
end

idx_left = idx_left(mask);
idx_right = idx_right(mask);
idx_subcort = idx_subcort(mask);
%%
%all subjects corr matrix
corr_all=zeros(max(parc(:)),max(parc(:)));      freq_all=corr_all;


 %U1_brain=cell(length(subjs),3);

for s = 1:length(subjs)       %through subjects
    subj = num2str(subjs(s));
    disp([num2str(s), ': ', subj]);
    
    
    %load data : mat files
    mat_name = [subj '.mat'];   
    temp_path = fullfile(timeseries_path, mat_name);
    data = load(temp_path);
    
    t= table2array(data.scans(1,2)); 
    %W_scans=nan(length(mask_ind),t,scans);
    
    next=1;
    
    %rest variables for each subjects
    all_scans = zeros(max(parc(:)),max(parc(:)));  all_freq_scans=all_scans; 
    timeseries_115parc = zeros(max(parc(:)), 1200);

    for ii=1:scans       % loop through fMRI scan metrices
        timeseries = cell2mat(data.Vp_clean(ii,1));
       
        if  isempty(timeseries)==1 %SKIP empty scans
            X = [num2str(s),': ',subj,' ',num2str(ii),'th scan is empty'];disp(X)
            no_scan(next,:) = cellstr(X);
            next=next+1;
            continue           
        else
            
             % -------parcellation------------------
               parc_mask=parc(mask_ind);     

                    for j = 1:max(parc_mask(:))
                       temp = timeseries(parc_mask==j,:);
                       [x,~] =  find(temp(:,1)== 0);
                       temp(unique(x),:)=[];                        
                       timeseries_115parc(j,:) = mean(temp);
                    end
               end

             %calculate correlation matrix for each parcellated scan        
             scan_corr = corr(timeseries_115parc');
             %all scans
             all_scans = all_scans + scan_corr;  %sum of correlation matrices

             %# of repeats for non-infinite values 
             all_freq_scans = all_freq_scans + isfinite(scan_corr); 
     
    end %scans   
    
    % compute scans average here for each subjects
    corr_avgall = all_scans ./ all_freq_scans;
    
        %.........this part added for calculating avg of all subject..........%
        %STORE DATA of all subjects   
        %averaging
        corr_avgall(isnan(corr_avgall))=0;
        corr_all = corr_all + corr_avgall;  %sum of correlation matrices %reset out of subjects loop
        %# of repeats for non-infinite values 
        freq_all = freq_all + isfinite(corr_avgall); %reset out of subjects loop

        %......................................................................%

     end %subjects
     
         % compute average of all subjects here
        corr_avgall = corr_all ./ freq_all;
        
        cd /data1/rubinov_lab/Neda/mika
        save('allHCPsubjs_115avgCorr.mat','corr_avgall','-v7.3') %updated in january 28th
        imagesc(corr_avgall)
        
    %%  
        %AFTER averaging--> fullzeros rows and column are replced with  Nan values (because these values were originally NaN) 
        zero_lh_all=(corr_avgall(:,1)==0); corr_avgall(zero_lh_all,:)=NaN;corr_avgall(:,zero_lh_all)=NaN;


 %%  pass data to function

    data_size = {size(corr_avgall,1)};
    
   % Get indices of finite values (non NaNs)
   [xf_l,~]=find(isfinite(corr_avgall(:,1:20)));

   
   ix_finite = {unique(xf_l)};
   
   % Get indices of infinite values (NaNs)
   
   xi_l = setdiff([1:size(corr_avgall,1)]',xf_l);
  
   %exclude nans --> prepare function input without nans
  corr_avgall(unique(xi_l),:)=[]; corr_avgall(:,unique(xi_l))=[];
  

    %-----------------compute diffusion embedding ------------------------
    % inputs: W= timeseries matrix, c= number of output gradients, r= number of computed singular vectors (to speed up)
    % output: U1= gradient maps
    
    disp([subj, 'gradient map calculation started ...']);
    c=1;    %1st gradient
    W_brain = {corr_avgall}; % contains voxel timesries of lh, rh, and subcortical separately
    
    for j=1:length(W_brain)      
        U1 = nan(data_size{1,j},1);
        U1(ix_finite{1,j}) = diffusion_embedding(W_brain{1,j}, c);
        
        U1_brain{s,j} = U1; % a 1x3 cell for each subject
    end
    
    disp([num2str(s), ' : ', subj ' finished']);
    
%end %subjects

cd /data1/rubinov_lab/Neda/Gradient
save('Gradient_allsubjs_avg.mat','U1_brain','-v7.3')
disp('result has been saved!');

%% we have a gradinet value for each brain region based on our parcellation (115)
% set the gradient value to all voxels located in each specific region

vol =zeros(91,109,91);
parc_vol = parc_file.parc;
region_val = U1_brain{1,1};

for i=1:max(parc)       
    idx = find((parc_vol ==i));
    vol(idx) = region_val(i); 
end

for i = 1:91; imagesc(vol(:, :, i)); axis equal; axis off;colorbar; caxis([-2, 2]); pause; end

%%
save('Gradient_allsubjs_avg_vol.mat','vol','-v7.3')


%
%% -------------------------ploting------------------------------------------

%115 parcel
Hoacer=U1_brain{1,1};
%lh_label indx in parc label file --> 1:48,   97:103, 114
%rh_label indx in parc label file --> 49:96, 104:110, 113

lh = [Hoacer(1:48,:); Hoacer(97:103,:); Hoacer(114,:)];
rh = [Hoacer(49:96,:);Hoacer(104:110,:); Hoacer(113,:)];

[x,y] = find(isnan(lh));
y=unique(y);

lh(:,y)=[];
rh(:,y)=[];


figure, plot(lh, rh, '.'); axis square, hold on
xlabel("left hem."), ylabel("right hem."),
title("Gradient, HCP Allsubjects, corr : "+corr(lh(:), rh(:)))




