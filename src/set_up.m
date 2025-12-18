% Set up all paths and constants required for later analysis.
% ---- [12/12/2023 @Penghui Du] Refactored this code. 
% ---- [07/12/2025 @Penghui Du] Updated formats

%% Set up all related paths

% Main directory for all source codes and data
work_dir = '/home/maomao/metabolic_connectivity';
% work_dir = '\\wsl.localhost\ubuntu-22.04\home\maomao\metabolic_connectivity';
deriv_dir = fullfile(work_dir, 'derivatives');

setenv('SUBJECTS_DIR', fullfile(deriv_dir, 'freesurfer'));  
setenv('CONTE', fullfile(work_dir, 'utils', 'Conte69_atlas-v2.LR.32k_fs_LR.wb'))
setenv('RS', fullfile(work_dir, 'utils', 'standard_mesh_atlases', 'resample_fsaverage'))

% fs_LR_32k standard atlas
conte_dir = fullfile(work_dir, 'utils/Conte69_atlas-v2.LR.32k_fs_LR.wb');

% Source codes from (Gordon, 2016)
gordon_dir = fullfile(work_dir, 'utils/Gordon2016Surface_parcellation_distribute-20agwt4_mod');

% Directory to Glasser atlas
glasser_dir = fullfile(work_dir, 'utils/Glasser_et_al_2016_HCP_MMP1.0_kN_RVVG/Q1-Q6_RelatedValidation210/MNINonLinear/fsaverage_LR32k');

sub_name_list = {};
for sub_idx = 1: 27
    if sub_idx == 3 || sub_idx == 10 || sub_idx == 24
        continue
    end
    sub_name_list{end+1} = num2str(sub_idx, 'sub%02d');
end
n_subs = length(sub_name_list);

addpath(genpath(fullfile(work_dir, 'src')));
addpath(fullfile(work_dir, 'utils'));
addpath(fullfile(work_dir, 'utils/BCT/2019_03_03_BCT'));
addpath(fullfile(work_dir, 'utils/cifti-matlab'));
addpath(fullfile(work_dir, 'utils/Conte69_atlas-v2.LR.32k_fs_LR.wb'));
addpath(fullfile(work_dir, 'utils/Gordon2016Surface_parcellation_distribute-20agwt4_mod'));
addpath(fullfile(work_dir, 'utils/CBIG-matlab-DSP'));
addpath(fullfile(work_dir, 'utils/CBIG-SDv1.5.1-svn593_BasicTools'));
addpath(fullfile(work_dir, 'utils/CBIG-utilities-DSP'));
addpath(fullfile(work_dir, 'utils/Schaefer2018_LocalGlobal/Code'));
addpath(fullfile(work_dir, 'utils/Schaefer2018_LocalGlobal/Code/lib'));
addpath(fullfile(work_dir, 'utils/CBIG/utilities/matlab/surf'));
addpath(fullfile(work_dir, 'utils/BrainSpace-0.1.20/BrainSpace-0.1.20/matlab'))

spm_dir = fullfile(work_dir, 'utils/');
addpath(fullfile(spm_dir, 'spm12:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/xjview:'));
addpath(fullfile(spm_dir, 'spm12/matlabbatch/cfg_basicio:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/Shoot:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/OldSeg:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/OldNorm:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/Longitudinal:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/FieldMap:'));
addpath(fullfile(spm_dir, 'spm12/toolbox/DARTEL:'));
addpath(fullfile(spm_dir, 'spm12/config:'));
addpath(fullfile(spm_dir, 'spm12/matlabbatch:'));
addpath(fullfile(spm_dir, 'spm12/spm_orthviews:'));

%% Setting up parameters
    
% Hemisphere names
HEMS = {'L'; 'R'};
hems = {'l'; 'r'};
hems_h = {'lh'; 'rh'};
hems_full = {'left'; 'right'};

% Sigma for geodesic smoothing applied to gradient maps (in mm)
grad_smooth = 2.55; 

% Decimate factor for individual structural surface resampling
d_fac = '0.1';

% Percentage for thresholding and generating parcels
threshperc = .35;

%% Related parameters for fs_LR_32k atlas

% Number of vertices per hemisphere (use 32492 for 32K_fs_LR standard)
v_hem = 32492; 
n_lh = v_hem;
n_rh = v_hem;
ns = {n_lh, n_rh};
v_hems = {n_lh, n_rh};

% Location of surface node neighbors file from caret -surface-topology-neighbors
neighbors_dir = fullfile(gordon_dir, 'node_neighbors.txt'); 

% Location of medial walls (midwall structures will be excluded)
midwall_l_dir = fullfile(gordon_dir, 'medial_wall.L.32k_fs_LR.func.gii');
midwall_r_dir = fullfile(gordon_dir, 'medial_wall.R.32k_fs_LR.func.gii');

% Medial wall mask for both left and right hems (1 for midwall)
midwall_l_mask = gifti(midwall_l_dir);
midwall_l_mask = logical(midwall_l_mask.cdata);
midwall_r_mask = gifti(midwall_r_dir);
midwall_r_mask = logical(midwall_r_mask.cdata);
midwall_masks = {midwall_l_mask, midwall_r_mask};
midwall_mask = [midwall_l_mask; midwall_r_mask];
midwall_mask = midwall_mask;
valid_indices = {find(~midwall_l_mask) - 1, find(~midwall_r_mask) - 1};

% Number of vertices in each hemishere, excluding midwall
n_lh_nomid = sum(~midwall_l_mask);
n_rh_nomid = sum(~midwall_r_mask);
n_nomid_hems = {n_lh_nomid, n_rh_nomid};
hem_indices_nomid = {1: n_lh_nomid, (n_lh_nomid + 1) : (n_lh_nomid + n_rh_nomid)};
    
% Read in node neighbor file of fs_LR_32k
buf_size = 16384;
[neighbors(:,1), neighbors(:,2), neighbors(:,3), neighbors(:,4), ...
 neighbors(:,5), neighbors(:,6), neighbors(:,7),] = textread( ...
    neighbors_dir, '%u %u %u %u %u %u %u', ...
    'delimiter', ' ', ...
    'bufsize', buf_size, ...
    'emptyvalue', NaN...
); %#ok<DTXTRD> 
neighbors = neighbors + 1;

%% Load Yeo 7 network / 17 network parcellation atlas
% Loading 7 / 17 networks parcellation atlas
rsn_atlas_L_gifti = gifti([conte_dir '/RSN-networks.L.32k_fs_LR.label.gii']);
rsn_atlas_R_gifti = gifti([conte_dir '/RSN-networks.R.32k_fs_LR.label.gii']);

rsn_atlas_7nets_L = rsn_atlas_L_gifti.cdata(:, 1) - 37;
rsn_atlas_7nets_L(rsn_atlas_7nets_L <= 0) = nan;

rsn_atlas_7nets_R = rsn_atlas_R_gifti.cdata(:, 1) - 35;
rsn_atlas_7nets_R(rsn_atlas_7nets_R <= 0) = nan;

rsn_atlas_7nets_labels = [rsn_atlas_7nets_L; rsn_atlas_7nets_R];
rsn_atlas_7nets_labels = rsn_atlas_7nets_labels(~midwall_mask);
rsn_atlas_7_names = {'Dorsal Attention', 'Frontoparietal', 'Default', ...
    'Visual', 'Limbic', 'Somatomotor', 'Ventral Attention'};
rsn_atlas_7_colors = rsn_atlas_L_gifti.labels.rgba(39:45 , 1:3);
rsn_atlas_7_colors(5, :) = rsn_atlas_7_colors(5, :) ./ 1.35;

rsn_atlas_17nets_L = rsn_atlas_L_gifti.cdata(:, 2) - 44;
rsn_atlas_17nets_L(rsn_atlas_17nets_L <= 0) = nan;

rsn_atlas_17nets_R = rsn_atlas_R_gifti.cdata(:, 2) - 42;
rsn_atlas_17nets_R(rsn_atlas_17nets_R <= 0) = nan;

rsn_atlas_17nets_labels = [rsn_atlas_17nets_L; rsn_atlas_17nets_R];
rsn_atlas_17_names = rsn_atlas_L_gifti.labels.name(46:62);
rsn_atlas_17_colors = rsn_atlas_L_gifti.labels.rgba(46:62, 1:4);

%% Load Glasser atlas
glasser_rois = cifti_read([glasser_dir '/Q1-Q6_RelatedValidation210.CorticalAreas_dil_Final_Final_Areas_Group_Colors_with_Atlas_ROIs2.32k_fs_LR.dlabel.nii']);
glasser_atlas_nomid = int32(glasser_rois.cdata(1: (n_lh_nomid + n_rh_nomid)));
glasser_atlas = zeros(v_hem * 2, 1);
glasser_atlas(~midwall_mask) = glasser_atlas_nomid;
glasser_rois_info = glasser_rois.diminfo{2}.maps.table(2: 361);
glasser_rois_color_table = zeros(360, 3);
for roi_idx = 1: 360
    glasser_rois_color_table(roi_idx, :) = glasser_rois_info(roi_idx).rgba(1: 3);
end

%% Load Schaefer 400 Atlas
schaefer_400_atlas = cifti_read(fullfile(work_dir, 'utils', 'Schaefer2018_LocalGlobal', 'Parcellations', 'HCP', 'fslr32k', 'cifti', 'Schaefer2018_400Parcels_7Networks_order.dlabel.nii')).cdata;
schaefer_400_atlas_nomid = schaefer_400_atlas(~midwall_mask);
