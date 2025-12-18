%% Use Group-Level Boundary Maps to generate parcels, and get fPET brain communities

%% 0. Community Detection for dALFF
clear;
set_up;
do_regress = true;
rel_path = fullfile('BOLD', 'all_ses');
func_name = 'prec_bet_bpass_pscstd_ts';
get_appends;
parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
generate_parcels;
load_all_subs_data;
all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);

n_iter = 10000;
for n_nets = 2: 8
    community_detection_louvain;
end

%% 1. Community Detection for fMRI
clear;
set_up;
do_regress = true;
rel_path = fullfile('BOLD', 'all_ses');
save_path = rel_path;
func_name = 'prec_V4d_compcorr';
get_appends;
% parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];

parcel_filestem = [func_name '.Schaefer_400ROIs.parcel'];
% generate_parcels;
load_all_subs_data;

parcels_withmid = schaefer_400_atlas;
parcels_nomid = schaefer_400_atlas_nomid;
all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);

gradients_dw;
% 
% n_iter = 10000;
% for n_nets = 2: 8
%     community_detection_louvain;
% end


%% 2. Community Detection for fPET Rand Phase
% clear
% set_up;
ts_smooth = 4.25;
do_regress = true;
rel_path = fullfile('fPET', 'PVC');
save_path = rel_path;
func_name = 'PVC';
filt_time = -1;
get_appends;
% parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
% parcel_filestem = [func_name '.Schaefer_400ROIs.parcel'];
% generate_parcels;

load_all_subs_data;
parcels_withmid = glasser_atlas;
parcels_nomid = glasser_atlas_nomid;
%%

all_subs_windowed = [];

for i = 1:8:size(all_subs_data,2)-7
    all_subs_windowed = [all_subs_windowed, mean(all_subs_data(:, i:i+7), 2)];
end

all_subs_windowed_parc = zeros(max(glasser_atlas_nomid), size(all_subs_windowed, 2));
for parc_idx = 1: max(glasser_atlas_nomid)
    all_subs_windowed_parc(parc_idx, :) = mean(all_subs_windowed(glasser_atlas_nomid == parc_idx, :), 1);
end
all_subs_windowed_parc_glasser = zeros(size(all_subs_windowed));
for parc_idx = 1: max(glasser_atlas_nomid)
    for time_idx = 1: size(all_subs_windowed_parc, 2)
        all_subs_windowed_parc_glasser(glasser_atlas_nomid == parc_idx, time_idx) = all_subs_windowed_parc(parc_idx, time_idx);
    end
end
cifti_write(create_cifti(all_subs_windowed_parc_glasser, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'temp.dtseries.nii');


% all_subs_fc_parc = get_parcellated_fc(all_subs_data(:, start: start+74), parcels_nomid);
% plot_network_connectivity(all_subs_data, glasser_atlas_nomid, rsn_atlas_7nets_labels);
% n_iter = 10000;
% for n_nets = 2: 8
%     community_detection_louvain;
% end
% gradients_dw;
% close all;
%%
x = cifti_read('prec_V4d_compcorr.native_ds0.1.to_fs_LR_32k.parcel_0.35.dlabel.nii').cdata;
cifti_write(create_cifti(x, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'bb.dtseries.nii');
%% 3. Community Detection for fPET (DIfferent Filtering)
clear
set_up;
ts_smooth = 4.25;
do_regress = true;
rel_path = fullfile('fPET', 'PVC.excl30.dr3');
func_name = 'PVC.excl30.dr3';
for filt_time = [-64, -1, 64]
    get_appends;
    parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
    generate_parcels;
    load_all_subs_data;
    all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);
    n_iter = 10000;
    for n_nets = 2: 8
        community_detection_louvain;
    end
    gradients_dw;
end
close all;

%% 4. Community Detection for fPET (Reproducibility Groups)
clear;
set_up;
ts_smooth = 4.25;
do_regress = true;
func_name = 'PVC.excl30.dr3';

rng(19260817)
rand_idx = randperm(24);
sub_name_lists = {sub_name_list(rand_idx(1:12)), sub_name_list(rand_idx(13:24))};
glasser_fc_groups = {};
glasser_gradient_groups = {};
for group_idx = 1: 2
    sub_name_list = sub_name_lists{group_idx};
    rel_path = 'fPET/PVC.excl30.dr3';
    save_path = ['fPET/PVC.excl30.dr3.reprod_group' num2str(group_idx)];
    
    get_appends;
    load_all_subs_data;
    rel_path = save_path;
    parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
    % parcel_filestem = [func_name '.Glasser_360ROIs'];
    generate_parcels;
    % parcels_nomid = glasser_atlas_nomid;
    % parcels_withmid = glasser_atlas;
    all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);
    n_iter = 200000;
    for n_nets = [2, 4]
        community_detection_louvain;
    end
    gradients_dw;
    % glasser_gradient_groups{group_idx} = gm.gradients{1};
    % figure;
    % plot_network_connectivity(all_subs_data, glasser_atlas_nomid, rsn_atlas_7nets_labels);
end
% close all;

%% 5. Plot Connectivity Matrices
% clear;

set_up;
ts_smooth = 4.25;
do_regress = true;
rel_path = fullfile('fPET', 'PVC.excl30.dr3');
func_name = 'PVC.excl30.dr3';
save_path = rel_path;
figure;
tcl = tiledlayout(2, 5);
for filt_time_ = {256, 128, 64, 48, -1, -48, -64, -128, -256, -2}
    disp(['---- Processing ' num2str(filt_time_{1})]);
    filt_time = filt_time_{1};
    if filt_time == -2
        filt_time = -1; 
        rel_path = fullfile('fPET', 'PVC.excl30.dr3.rand_phase1');
        func_name = 'PVC.excl30.dr3.rand_phase1';
        save_path = rel_path;
    end
    nexttile(tcl);
    get_appends;
    load_all_subs_data;
    % parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
    % parcel_filestem = [func_name '.Glasser_360ROIs.parcel'];
    % generate_parcels;
    plot_network_connectivity(all_subs_data, glasser_atlas_nomid, rsn_atlas_7nets_labels);
    % all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);
    % gradients_dw;
    title(filt_append);
    colormap(slanCM('coolwarm'));
end

%%
% X: N x T
X = all_subs_data;
[N,T] = size(X);
b = 100;
Ttrim = floor(T/b)*b;        % 丢弃尾巴
X1 = X(:,1:Ttrim);           % 如果不想丢尾巴，见方法3
X_sum = reshape(sum(reshape(X1, N, b, []), 2), N, []);  % N x (Ttrim/100)

%%


ax = flip(findall(gcf, 'Type', 'Axes'));  % 确保顺序从第一个 tile 到最后

% 设置每个 subplot 的 clim
clims = {
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]; 
    [-0.1 0.1]
};

for i = 1:length(ax)
    caxis(ax(i), clims{i});
end
%%

set_up;
filt_time = -1;
func_name = 'PVC.excl30.dr3';
rel_path = 'fPET/PVC.excl30.dr3';
ts_smooth = 4.25;
do_regress = true;
get_appends;
save_path = rel_path;
load_all_subs_data;
% parcels_withmid = glasser_atlas;
% parcels_nomid = glasser_atlas_nomid;

parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
% parcel_filestem = [func_name '.Glasser_360ROIs.parcel'];
generate_parcels;
all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);
% parcel_filestem = [func_name filt_append '.Glasser_360ROIs.parcel'];
% gradients_dw;

% 
% plot_network_connectivity(all_subs_data, glasser_atlas_nomid, rsn_atlas_7nets_labels);

%% Estimating Silhouette Score of given parcellation

ts_smooth = 4.25;
filt_time = 64;
do_regress = true;
rel_path = fullfile('fPET', 'PVC.excl30.dr3');
func_name = 'PVC.excl30.dr3';
get_appends;
load_all_subs_data;
parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
generate_parcels;
all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);
cd(fullfile(deriv_dir, 'group_mapping', rel_path));
threshold = -1;
n_iter = 10000;
silhouette_avg_all = [];
silhouette_all = [];
parcels = cifti_read([parcel_filestem '_' num2str(threshperc) '.dlabel.nii']).cdata;
n_parc = max(parcels);

for n_nets = 2: 8
    fprintf('---- Currently Evaluating: n_nets=%d\n', n_nets);
    networks = cifti_read([parcel_filestem '_' num2str(threshperc) '.' num2str(n_nets) 'nets.' num2str(n_iter) 'iters.dlabel.nii']).cdata;
    M = zeros(n_parc, 1);  
    for parc_idx = 1: n_parc
        M(parc_idx) = mean(networks(parcels == parc_idx));
    end
    silhouette_all = [silhouette_all, mean(silhouette(all_subs_fc_parc, M))];

end

%% Plot Silhouette Scores
[ax,h1,h2] = plotyy(2:8, silhouette_fpet, 2:8, silhouette_bold);
set(ax(1),'YLim',[-0.04 0.16]);
set(ax(2),'YLim',[-0.1 0.5]);
set(ax(1),'XLim',[2, 8]);
set(ax(2),'XLim',[2, 8]);
set(h1,'LineWidth',2);
set(h2,'LineWidth',2);


set(ax(1),'Box','off');
set(ax(1),'YTick',-0.04:0.04:0.16, 'FontName', 'Helvetica', 'FontSize', 11);
set(ax(2),'YTick',-0.1:0.1:0.5, 'FontName', 'Helvetica', 'FontSize', 11);
legend({'fPET MC', 'fMRI FC'}, 'FontName', 'Helvetica', 'FontSize', 12);

%% Plot variance explained by each gradient
plot(1:15, explained_fpet(1:15) / sum(explained_fpet), 'LineWidth',2); hold on;
plot(1:15, explained_bold(1:15) / sum(explained_bold), 'LineWidth',2);
xlim([1, 15])
legend({'fPET MC', 'fMRI FC'}, 'FontName', 'Helvetica', 'FontSize', 12);

%% Plot scatter plot of two FC matrices (with r and p)
% 提取 FC 数据
group1_glasser_fc = glasser_fc_groups{1};
group2_glasser_fc = glasser_fc_groups{2};

% 取上三角（排除对角线）
idx = triu(true(size(group1_glasser_fc)), 1); 
a_vals = group1_glasser_fc(idx);
b_vals = group2_glasser_fc(idx);

a_vals = bounds1;
b_vals = bounds2;

a_vals = glasser_gradient_groups{1}(:, 1);
b_vals = -1 * glasser_gradient_groups{2}(:, 1);

a_vals = sham_bounds;
b_vals = curv;

%% 创建散点图
figure;
scatter(a_vals, b_vals, 10, 'MarkerFaceColor', [0 0.447 0.741], 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.55);
% xlabel('Group 1 Gradient 1');
% ylabel('Group 2 Gradient 1');
axis square;
grid on;

% xlim([-0.1, 0.3]);
% ylim([-0.1, 0.3])
% 计算相关
[r, p] = corr(a_vals, b_vals, 'Type', 'Pearson');

% 标注 r 和 p 值
text_pos_x = 0.015;
text_pos_y = 0.036;
text(text_pos_x, text_pos_y, sprintf('r = %.3f, p < 0.001', r), ...
    'FontSize', 13, 'FontWeight', 'bold', 'BackgroundColor', 'w', 'EdgeColor', 'k');
