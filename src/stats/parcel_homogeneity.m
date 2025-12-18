%% Perform 1000 random rotations to 6 Parcellation 
parcel_name_list = {
    'Du_fMRI_403Parcels', ...
    'Du_fPET_386Parcels', ...
    'Glasser2016_360Parcels', ...
    'Gordon2016_333Parcels', ...
    'Schaefer2018_100Parcels', ...
    'Schaefer2018_400Parcels'...
};
n_iter = 20;

for parcel_name_ = parcel_name_list
    parcel_name = parcel_name_{1};
    cd([parcel_name '_Bootstrap']);
    for iter = 1: n_iter
        rot_mat = randomRotationMatrix();
        writematrix(rot_mat, 'transform.txt','Delimiter','tab');
        % Rotate midthickness and sphere surfaces
        system(['wb_command -surface-apply-affine '...
                '$CONTE/Conte69.L.midthickness.32k_fs_LR.surf.gii '...
                'transform.txt '...
                'Conte69.L.midthickness.random_rotated.32k_fs_LR.surf.gii']);
        system(['wb_command -surface-apply-affine '...
                '$CONTE/Conte69.R.midthickness.32k_fs_LR.surf.gii '...
                'transform.txt '...
                'Conte69.R.midthickness.random_rotated.32k_fs_LR.surf.gii']);
        system(['wb_command -surface-apply-affine '...
                '$CONTE/Conte69.L.sphere.32k_fs_LR.surf.gii '...
                'transform.txt '...
                'Conte69.L.sphere.random_rotated.32k_fs_LR.surf.gii']);
        system(['wb_command -surface-apply-affine '...
                '$CONTE/Conte69.R.sphere.32k_fs_LR.surf.gii '...
                'transform.txt '...
                'Conte69.R.sphere.random_rotated.32k_fs_LR.surf.gii']);
        % Rotate functional data according to generated surfaces
        system(['wb_command -cifti-resample ' ...
                parcel_name '.dlabel.nii COLUMN ' ...
                '$CONTE/template.dtseries.nii COLUMN ' ...
                'ADAP_BARY_AREA ENCLOSING_VOXEL ' ...
                num2str(iter, 'Bootstrap_%04d.dlabel.nii') ' '...
                '-left-spheres     $CONTE/Conte69.L.sphere.32k_fs_LR.surf.gii       Conte69.L.sphere.random_rotated.32k_fs_LR.surf.gii ' ...
                '-left-area-surfs  $CONTE/Conte69.L.midthickness.32k_fs_LR.surf.gii Conte69.L.midthickness.random_rotated.32k_fs_LR.surf.gii '...
                '-right-spheres    $CONTE/Conte69.R.sphere.32k_fs_LR.surf.gii       Conte69.R.sphere.random_rotated.32k_fs_LR.surf.gii ' ...
                '-right-area-surfs $CONTE/Conte69.R.midthickness.32k_fs_LR.surf.gii Conte69.R.midthickness.random_rotated.32k_fs_LR.surf.gii'...
        ]);
        system('rm -rf Conte69* transform.txt');

    end
    cd('..');
end



%% Load data of all subjects

all_subs_data = cifti_read('PVC.excl30.dr3.native_ds0.1.to_fsLR_32k.group_concat.dtseries.nii').cdata;
all_subs_fc = calculate_fc(all_subs_data, []);
midwall_mask = logical([
    1 - gifti('nonmedial_wall.L.32k_fs_LR.func.gii').cdata; ...
    1 - gifti('nonmedial_wall.R.32k_fs_LR.func.gii').cdata ...
]);

%% Calculate parcel homogeneity for each rotated parcellation
clc;
cd(fullfile(deriv_dir, 'group_mapping', 'homogeneity'))
parcel_name_list = {
    'Du_fMRI_403Parcels', ...
    'Du_fPET_386Parcels', ...
    'Glasser2016_360Parcels', ...
    'Gordon2016_333Parcels', ...
    'Schaefer2018_100Parcels', ...
    'Schaefer2018_400Parcels'...
};

mean_homogeneity_rot_all = {
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1) ...
};
mean_homogeneity_real_all = {
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1), ...
    zeros(200, 1) ...
};

for parcel_idx = 1:6
    parcel_name = parcel_name_list{parcel_idx};
    cd([parcel_name '_Bootstrap']);
    disp(['---- Processing ' parcel_name]);
    real_parcel_nomid = cifti_read([parcel_name '.dlabel.nii']).cdata(~midwall_mask);

    % Calculate homogeneity of random rotated parcellations
    for iter = 1: n_iter
        disp(['    ---- Iter ' num2str(iter)]);
        rot_parcel_withmid = cifti_read(num2str(iter, 'Bootstrap_%04d.dlabel.nii')).cdata;
        if parcel_idx <= 2
            rot_parcel_withmid = rot_parcel_withmid - 1;
        end
        rot_parcel_nomid = rot_parcel_withmid(~midwall_mask);

        actual_n_parc = 0;
        homogeneity_rot = 0;
        homogeneity_real = 0;
        for parc_idx = 1: max(real_parcel_nomid)
            if mod(parc_idx, 50) == 0
                disp(['        ---- parc_idx = ' num2str(parc_idx)]);
            end
            if any(midwall_mask(rot_parcel_withmid == parc_idx))
                continue
            end
            actual_n_parc = actual_n_parc + 1;
            homogeneity_rot = homogeneity_rot + calculate_homogeneity(all_subs_fc(rot_parcel_nomid == parc_idx, :));
            homogeneity_real = homogeneity_real + calculate_homogeneity(all_subs_fc(real_parcel_nomid == parc_idx, :));
        end
        homogeneity_rot = homogeneity_rot / actual_n_parc;
        homogeneity_real = homogeneity_real / actual_n_parc;
        mean_homogeneity_rot_all{parcel_idx}(iter) = homogeneity_rot;
        mean_homogeneity_real_all{parcel_idx}(iter) = homogeneity_real;
        disp(['    ---- Bootstrap n_parc=' num2str(actual_n_parc) ', rotated homogeneity=' num2str(homogeneity_rot) ', real homogeneity=' num2str(homogeneity_real)])
    end
    cd('..')
end

%% ===== Plot: bootstrap scatter + mean/CI + real point + significance =====
atlases = 1:6;                 % 需要画哪些 atlas；你当前只算了某一个就填对应索引
alpha   = 0.05;
figure('Color','w'); hold on;

xgap = 1.2;                    % x 轴上各 atlas 的间距
jit  = 0.06;                   % 散点的左右抖动范围

xticks_vals = zeros(numel(atlases),1);
colors_boot = [0.3 0.5 0.9];   % bootstrap 均值/误差棒颜色（可改）
for k = 1:numel(atlases)
    i = atlases(k);
    x0 = k*xgap;                  % 该 atlas 的 x 位置
    xticks_vals(k) = x0;

    % --- 取出本 atlas 的 bootstrap 值与真实值
    bs = mean_homogeneity_rot_all{i};
    bs = bs(:);
    bs = bs(~isnan(bs) & bs~=0);  % 过滤占位 0/NaN
    if isempty(bs)
        warning('Atlas %d has no bootstrap values. Skipping.', i);
        continue;
    end
    real_val = mean_homogeneity_real_all(i);

    % --- bootstrap 统计量（均值、95% CI）
    mu = mean(bs);
    lo = prctile(bs, 2.5);
    hi = prctile(bs,97.5);

    % --- 双侧经验 p 值（+1 修正避免 0）
    n  = numel(bs);
    p_upper = (sum(bs >= real_val) + 1) / (n + 1);
    p_lower = (sum(bs <= real_val) + 1) / (n + 1);
    p = 2*min(p_upper, p_lower); p = min(p,1);
    z = (real_val - mu) / std(bs);   % 方便在图上展示效应方向

    % --- 画 bootstrap 散点
    x_scatter = x0 + (rand(n,1)-0.5)*2*jit;
    scatter(x_scatter, bs, 18, 'filled', ...
        'MarkerFaceColor', [0.7 0.82 1.0], 'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', 0.6);

    % --- 画均值与 95% CI 误差棒
    errorbar(x0, mu, mu-lo, hi-mu, 'o', ...
        'LineWidth', 1.6, 'CapSize', 10, ...
        'Color', colors_boot, 'MarkerFaceColor', colors_boot, 'MarkerEdgeColor', 'w');

    % --- 画真实值（红色菱形）
    plot(x0, real_val, 'p', 'MarkerSize', 9, ...
        'MarkerEdgeColor', [0.75 0 0], 'MarkerFaceColor', [1 0.3 0.3]);

    % --- 标注显著性（星号 + p 值）
    y_top = max([hi, real_val]) + 0.02*range([min(bs), max(bs), real_val, lo, hi]); % 动态上移一点
    if p < 0.001; stars = '***';
    elseif p < 0.01; stars = '**';
    elseif p < 0.05; stars = '*';
    else; stars = 'n.s.';
    end
    text(x0, y_top, sprintf('%s  p=%.3g\nΔ=%.3f  z=%.2f', stars, p, real_val-mu, z), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 9, 'Color', [0.2 0.2 0.2]);

end

% 轴与图例
xlim([min(xticks_vals)-xgap*0.6, max(xticks_vals)+xgap*0.6]);
ylabel('Parcel homogeneity (%)');
set(gca, 'XTick', xticks_vals, 'XTickLabel', parcel_name_list(atlases), ...
         'XTickLabelRotation', 20, 'TickDir', 'out', 'Box', 'off');

% 手工做个"样例图例"
plot(nan, nan, 'o', 'MarkerFaceColor', colors_boot, 'MarkerEdgeColor','w'); hold on;
plot(nan, nan, 'p', 'MarkerSize', 9, 'MarkerEdgeColor', [0.75 0 0], 'MarkerFaceColor', [1 0.3 0.3]);
legend({'Bootstrap samples (scatter)','Bootstrap mean \pm 95% CI','Real'}, 'Location','best');
title('Bootstrap vs Real parcel homogeneity');


%%
atlases = 1:6;
alpha   = 0.05;
figure('Color','w'); hold on;

xgap = 1.4;                % x轴间距
jit  = 0.15;               % real vs rotated 在x轴的偏移量

xticks_vals = zeros(numel(atlases),1);
for k = 1:numel(atlases)
    i = atlases(k);
    x0 = k*xgap; xticks_vals(k) = x0;

    % --- 取本 atlas 的值
    rot_vals = mean_homogeneity_rot_all{i}(:);
    real_vals = mean_homogeneity_real_all{i}(:);

    % 去掉占位0/NaN
    mask = ~isnan(rot_vals) & rot_vals~=0 & ~isnan(real_vals) & real_vals~=0;
    rot_vals  = rot_vals(mask);
    real_vals = real_vals(mask);
    n = numel(rot_vals);
    if n==0, continue; end

    % --- 配对散点 + 连线
    for j = 1:n
        plot([x0-jit, x0+jit], [rot_vals(j), real_vals(j)], '-', ...
             'Color', [0.6 0.6 0.6 0.5]); % 半透明灰线
    end
    scatter(repmat(x0-jit,n,1), rot_vals, 20, ...
        'o', 'MarkerFaceColor',[0.3 0.6 0.9], 'MarkerEdgeColor','none', 'MarkerFaceAlpha',0.7);
    scatter(repmat(x0+jit,n,1), real_vals, 20, ...
        'o', 'MarkerFaceColor',[1 0.4 0.4], 'MarkerEdgeColor','none', 'MarkerFaceAlpha',0.7);

    % --- 均值 ± SEM
    mu_rot  = mean(rot_vals);
    mu_real = mean(real_vals);
    se_rot  = std(rot_vals)/sqrt(n);
    se_real = std(real_vals)/sqrt(n);
    errorbar(x0-jit, mu_rot, se_rot, 'o', 'Color',[0 0.3 0.7], 'MarkerFaceColor',[0.3 0.6 0.9], 'LineWidth',1.2);
    errorbar(x0+jit, mu_real, se_real, 'o', 'Color',[0.7 0 0],   'MarkerFaceColor',[1 0.4 0.4], 'LineWidth',1.2);

    % --- 配对t检验
    [~,p,~,stats] = ttest(real_vals, rot_vals);
    diff_mean = mu_real - mu_rot;

    % --- 标注显著性
    y_top = max([rot_vals; real_vals]) + 0.02*range([rot_vals; real_vals]);
    if p < 0.001, stars = '***';
    elseif p < 0.01, stars = '**';
    elseif p < 0.05, stars = '*';
    else, stars = 'n.s.'; end
    text(x0, y_top, sprintf('%s  p=%.3g\nΔ=%.3f  t=%.2f', ...
        stars, p, diff_mean, stats.tstat), ...
        'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
        'FontSize',9, 'Color',[0.2 0.2 0.2]);
end

xlim([min(xticks_vals)-xgap*0.6, max(xticks_vals)+xgap*0.6]);
set(gca,'XTick',xticks_vals,'XTickLabel',parcel_name_list(atlases), ...
    'XTickLabelRotation',20,'TickDir','out','Box','off');
ylabel('Parcel homogeneity (%)');

legend({'Pair (rot→real)','Rotated','Real'}, 'Location','best');
title('Rotated vs Real parcel homogeneity (paired)');


%% Parcellation Performance

% function homogeneity = calculate_homogeneity(fc)
%     % fc: Size = (v_roi, 2*v_hem)
%     fc_std = fc - mean(fc, 1);  % Centralize each column
%     [~, ~, pc1] = svds(fc_std, 1);
%     scores = fc_std * pc1;
%     var_explained = (scores.^2) ./ sum(fc_std.^2, 2) * 100;
%     homogeneity = mean(var_explained);
% end

function h = calculate_homogeneity(fc)
    R = corrcoef(fc');
    h = mean(R(triu(true(size(R,1)),1)));
end
