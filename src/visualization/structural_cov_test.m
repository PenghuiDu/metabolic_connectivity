%% Testing the gradients of structural covariance

%% 1. Resampling all the cortical thickness data
set_up;

for sub_idx = 1: 27
    
    if sub_idx == 24
        continue
    end
    sub_name = num2str(sub_idx, "sub%02d");
    disp(['---- Currently Processing: ' sub_name])
    cd(fullfile(data_save_dir, sub_name, 'surf'));

    for ihemi = 1: 2
        hem = hems_h{ihemi};
        system(['mris_convert ' hem '.pial ' hem '.pial.surf.gii']);
        system(['mris_convert ' hem '.white ' hem '.white.surf.gii']);

        % Generate midthickness surface
        system(['wb_command -surface-average ' ...
                hem '.midthickness.surf.gii ' ... % Midthickness surface generated
                '-surf ' hem '.white.surf.gii ' ... % Surface input 1
                '-surf ' hem '.pial.surf.gii']); % Surface input 2
        system(['mris_convert ' hem '.midthickness.surf.gii ' hem '.midthickness']);

        % Convert cortical thickness to cifti format
        system(['mris_convert -c ' hem '.thickness ' hem '.midthickness ' hem '.thickness.func.gii']);


    end

    system(['wb_command -cifti-create-dense-timeseries '...
            'thickness.dtseries.nii '...
            '-left-metric lh.thickness.func.gii '...
            '-right-metric rh.thickness.func.gii ']);

    system(['wb_command -cifti-resample thickness.dtseries.nii COLUMN $CONTE/template.dtseries.nii COLUMN ' ...
            'ADAP_BARY_AREA CUBIC thickness.32k_fs_LR.dtseries.nii ' ...
            '-left-spheres lh.sphere.reg.surf.gii $RS/fs_LR-deformed_to-fsaverage.L.sphere.32k_fs_LR.surf.gii ' ...
            '-left-area-surfs lh.midthickness.surf.gii ' sub_name '.L.midthickness.32k_fs_LR.surf.gii ' ...
            '-right-spheres rh.sphere.reg.surf.gii $RS/fs_LR-deformed_to-fsaverage.R.sphere.32k_fs_LR.surf.gii ' ...
            '-right-area-surfs rh.midthickness.surf.gii ' sub_name '.R.midthickness.32k_fs_LR.surf.gii ']);
end

%% 2. Calculate Parcellated Structural Covariance and Gradients

thickness_list = zeros(64984, 24);
cnt = 0;

for sub_idx = 1: 27

    if sub_idx == 24 || sub_idx == 3 || sub_idx == 10
        continue
    end
    
    cnt = cnt + 1;
    sub_name = num2str(sub_idx, "sub%02d");
    disp(['---- Currently Processing: ' sub_name])
    cd(fullfile(data_save_dir, sub_name, 'surf'));
    thickness_list(:, cnt) = cifti_read('thickness.32k_fs_LR.dtseries.nii').cdata;
end
%% 3. Go to community_dec15 and generate parcels

%% 4. 

all_subs_data = thickness_list;
all_subs_data_parc = zeros(n_parcs, size(all_subs_data, 2));
for parc_idx = 1: n_parcs
    all_subs_data_parc(parc_idx, :) = mean(all_subs_data(parcels == parc_idx+1, :), 1);
end

all_subs_fc_parc = calculate_fc(all_subs_data_parc, []);
all_subs_fc_parc(logical(eye(size(all_subs_fc_parc)))) = 0;

% Construct the gradients
surf_lh = read_surface(fullfile(conte_dir, 'Conte69.L.very_inflated.32k_fs_LR.surf.gii'));
surf_rh = read_surface(fullfile(conte_dir, 'Conte69.R.very_inflated.32k_fs_LR.surf.gii'));


gm = GradientMaps('n_components', 2);
gm = gm.fit(all_subs_fc_parc, 'sparsity', 0);
new_parcels = parcels - 1;
new_parcels(new_parcels == -1) = 0;
obj=plot_hemispheres(gm.gradients{1}(:,1:2),{surf_lh,surf_rh}, ...
             'parcellation', new_parcels, ...
             'labeltext',{'Gradient 1','Gradient 2'});
cmap = slanCM('coolwarm');
cmap(1,:) = [0.78 0.78 0.78];    
colormap(cmap);

%%
[coeff,score,latent,tsquared,explained,mu] = pca(all_subs_fc_parc');
plot(0:size(explained, 1), [0 cumsum(explained)']);
xlim([0, 10]);
% ylim([0, 25]);
grid on;
% title(output_filestem, 'Interpreter','none', 'FontName', 'Helvetica', 'FontSize', 12);
xlabel('Principle Component', 'FontName', 'Helvetica', 'FontSize', 12);
ylabel('Percent of Variance Explained', 'FontName', 'Helvetica', 'FontSize', 12);

% Save the principle components
N_PCs = 10;
principle_components = zeros(size(parcels, 1), N_PCs);
for parc_idx = 1: n_parcs   
    for pc_idx = 1: N_PCs
        principle_components(parcels == parc_idx+1, pc_idx) = coeff(parc_idx, pc_idx);
    end
end
principle_components = principle_components(~midwall_mask, :);
cifti_write(create_cifti(principle_components, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], v_hems), ...
    fullfile('structural_cov.PCs_24subs.dtseries.nii')...
)

%% Load and compare gradients of metabolic connectivity / structural covariance
schaefer_400 = cifti_read(fullfile(work_dir, 'utils', 'Schaefer2018_LocalGlobal', ...
    'Parcellations', 'HCP', 'fslr32k', 'cifti', 'Schaefer2018_400Parcels_7Networks_order.dlabel.nii')).cdata;
sc_gradients = table2array(readtable(fullfile(work_dir, 'utils', 'strcov_gradient.csv')));
sc_gradients = sc_gradients(:, 1:2);
mc_gradients = gm.gradients{1}(:,1:2);


figure;
tcl = tiledlayout(2, 2);
for i = 1: 2
    for j = 1: 2
        
        nexttile(tcl);
        hold on;
        
        x = sc_gradients(:, i);
        y = mc_gradients(:, j);
        % 1. 绘制散点
        plot(x, y, 'o', 'MarkerSize', 6, 'Color', [0.2 0.2 0.8]);
        
        % 2. 拟合直线
        p = polyfit(x, y, 1);     % 一阶多项式拟合
        xfit = linspace(min(x), max(x), 100);
        yfit = polyval(p, xfit);
        plot(xfit, yfit, '-', 'LineWidth', 1.5, 'Color', [0.8 0.2 0.2]);
        
        % 3. 计算相关系数和p值
        [R,P] = corrcoef(x, y);   % 返回 2x2 矩阵
        r_val = R(1,2);
        p_val = P(1,2);
        
        % 4. 在图中标注 r 和 p
        xtext = min(x);
        ytext = max(y) + 0.05*(max(y)-min(y));  % 稍微高于最大值
        
        if p_val < 0.001
            expo = floor(log10(p_val));
            base = p_val / 10^expo;
            p_str = sprintf('%.1f \\times 10^{%d}', base, expo);
        else
            p_str = sprintf('%.3f', p_val);
        end

        
        % 拼出 LaTeX 格式字符串
        txt_str = sprintf('$r = %.2f$, $p = %s$', r_val, p_str);
        
        % 在图中标注
        text(xtext, ytext, txt_str, 'FontSize', 12, 'Interpreter', 'latex');


        xlabel('SC Gradient');
        ylabel('MC Gradient');
        % xlim([-0.1, 0.1]);
        % ylim([-0.05, 0.05]);
        title(['SC Gradient ' num2str(i) ' vs. MC Gradient ' num2str(j)]);
        grid on;
        box on;
        hold off;
    end
end