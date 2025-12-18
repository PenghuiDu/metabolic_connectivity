%% Build up graphs for surfaces
surf_lh = gifti(fullfile(conte_dir, 'Conte69.L.midthickness.32k_fs_LR.surf.gii'));
surf_rh = gifti(fullfile(conte_dir, 'Conte69.L.midthickness.32k_fs_LR.surf.gii'));

G_lh = make_graph(surf_lh);
G_rh = make_graph(surf_rh);

D_lh = distances(G_lh);
D_rh = distances(G_rh);


%% Load Boundaries of Schaefer Atlas
schaefer_100_atlas = cifti_read(fullfile(work_dir, 'utils', 'Schaefer2018_LocalGlobal', 'Parcellations', 'HCP', 'fslr32k', 'cifti', 'Schaefer2018_100Parcels_7Networks_order.dlabel.nii')).cdata;
schaefer_100_atlas_lh = schaefer_100_atlas(1:v_hem);
schaefer_100_atlas_rh = schaefer_100_atlas(v_hem+1:end);
schaefer_outline_lh = zeros(v_hem, 1);
schaefer_outline_rh = zeros(v_hem, 1);

clear neighbors;
for u = 1: v_hem
    v_list = neighbors(G_lh, u);
    on_boundary = false;
    u_lh = u;
    for v_idx = 1: length(v_list)
        v = v_list(v_idx);
        if schaefer_100_atlas_lh(u_lh) ~= schaefer_100_atlas_lh(v)
            on_boundary = true;
            break;
        end
    end
    schaefer_outline_lh(u_lh) = on_boundary;

    v_list = neighbors(G_rh, u);
    on_boundary = false;
    u_rh = u;
    for v_idx = 1: length(v_list)
        v_rh = v_list(v_idx);
        if schaefer_100_atlas_rh(u_rh) ~= schaefer_100_atlas_rh(v_rh)
            on_boundary = true;
            break;
        end
    end
    schaefer_outline_rh(u_rh) = on_boundary;
end

%% Calculate geodesic distance to Schaefer 100 boundaries
geodist_similarity_lh = zeros(v_hem, 1);
geodist_similarity_rh = zeros(v_hem, 1);
for v = 1: v_hem
    geodist_similarity_lh(v) = 1 / (1 + min(D_lh(v, logical(schaefer_outline_lh)) / 10));
    geodist_similarity_rh(v) = 1 / (1 + min(D_rh(v, logical(schaefer_outline_rh)) / 10));
end
geodist_similarity = [geodist_similarity_lh; geodist_similarity_rh];
cifti_write(create_cifti(geodist_similarity(~midwall_mask), ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), fullfile(work_dir, 'utils', 'Schaefer2018_100Parcels_7Networks_Distance_Map_Similarity.dtseries.nii'));


%% Calculate similarity to other boundary maps via dot product
data_dir = fullfile(deriv_dir, 'group_mapping', 'Synthetic');
geodist_similarity = cifti_read(fullfile(work_dir, 'utils', 'Schaefer2018_100Parcels_7Networks_Distance_Map_Similarity.dtseries.nii')).cdata;
cd(data_dir);

regress_append_list = {'', '.regressed'};
synth_append_list = {'', '.SNR1', '.SNR0.1', '.SNR0.05', '.rand_phase1'};
similarity = zeros(2, 5);

for i = 1: 2
    for j = 1: 5
        regress_append = regress_append_list{i};
        synth_append = synth_append_list{j};
        bounds = [
            cifti_read(['Synth_Schaefer_100Parcels_7Networks' synth_append '.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads' regress_append '.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii']).cdata;
            cifti_read(['Synth_Schaefer_100Parcels_7Networks' synth_append '.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads' regress_append '.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii']).cdata;
        ];
        bounds(bounds < 0.2) = 0;
        similarity(i, j) = sum(geodist_similarity .* bounds);
    end
end
%% Settings
data_dir = fullfile(deriv_dir, 'group_mapping', 'Synthetic');
geo_sim  = cifti_read(fullfile(work_dir,'utils', ...
    'Schaefer2018_100Parcels_7Networks_Distance_Map_Similarity.dtseries.nii')).cdata;

regress_suffix = {'', '.regressed'};        % 2
synth_suffix   = {'', '.SNR1', '.SNR0.1', '.SNR0.05', '.rand_phase1'}; % 5
threshold_values = 0.10:0.01:0.30;

cosine_sim = @(a,b) (sum(a.*b)) / (sqrt(sum(a.^2))*sqrt(sum(b.^2)) + eps);

get_bounds = @(suf_s, suf_r) [ ...
    cifti_read(['Synth_Schaefer_100Parcels_7Networks' suf_s ...
    '.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads' suf_r ...
    '.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii']).cdata; ...
    cifti_read(['Synth_Schaefer_100Parcels_7Networks' suf_s ...
    '.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads' suf_r ...
    '.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii']).cdata ];

n_reg = numel(regress_suffix);
n_syn = numel(synth_suffix);

%% Storage
soft_similarity   = zeros(n_reg, n_syn);         % 无阈值 soft 余弦相似度
threshold_scores  = cell(n_reg, n_syn);          % 阈值–相似度曲线（与 threshold_values 对齐）
roc_fp            = cell(n_reg, n_syn);          % ROC: FPR
roc_tp            = cell(n_reg, n_syn);          % ROC: TPR
pr_rec            = cell(n_reg, n_syn);          % PR: Recall
pr_prec           = cell(n_reg, n_syn);          % PR: Precision
auc_roc           = zeros(n_reg, n_syn);
auc_pr            = zeros(n_reg, n_syn);

%% Main loop
g = double(geo_sim(:));   % 模板距离相似度（向量化）
for i = 1:n_reg
    for j = 1:n_syn
        b_mat = get_bounds(synth_suffix{j}, regress_suffix{i});
        b = double(b_mat(:));                    % 连续 boundary 强度

        % 1) soft 余弦相似度（无阈值）
        soft_similarity(i,j) = cosine_sim(g, b);

        % 2) 阈值–相似度曲线（0.10–0.30）
        s = zeros(size(threshold_values));
        for k = 1:numel(threshold_values)
            B = double(b >= threshold_values(k));
            s(k) = cosine_sim(g, B);
        end
        threshold_scores{i,j} = s;

        % 3) ROC / PR / AUC（使用连续分数 b 与给定 gt_mask）
        [fp, tp] = perfcurve(logical(gt_mask(:)), b, 1);
        [rec, prec] = perfcurve(logical(gt_mask(:)), b, 1, 'xCrit','reca','yCrit','prec');
        roc_fp{i,j} = fp;  roc_tp{i,j} = tp;
        pr_rec{i,j} = rec; pr_prec{i,j} = prec;
        auc_roc(i,j) = trapz(fp, tp);
        auc_pr(i,j)  = trapz(rec, max(prec,0));
    end
end
%% Plot: 阈值–相似度曲线 (比较 reg vs non-reg)
figure('Color','w'); 
tiledlayout(1, numel(synth_suffix), 'Padding','compact','TileSpacing','compact');
for j = 1:n_syn
    nexttile;
    hold on;
    plot(threshold_values, threshold_scores{1,j}, '-o', 'LineWidth',1.2); % non-reg
    plot(threshold_values, threshold_scores{2,j}, '-s', 'LineWidth',1.2); % reg
    hold off; grid on
    xlabel('threshold'); ylabel('cosine');
    title(synth_suffix{j}(2:end));
    legend({'non-reg','regressed'}, 'Location','best');
end

%% Plot: ROC (比较 reg vs non-reg)
figure('Color','w'); 
tiledlayout(1, numel(synth_suffix), 'Padding','compact','TileSpacing','compact');
for j = 1:n_syn
    nexttile;
    hold on;
    plot(roc_fp{1,j}, roc_tp{1,j}, 'LineWidth',1.2);
    plot(roc_fp{2,j}, roc_tp{2,j}, 'LineWidth',1.2);
    plot([0 1],[0 1],'--k');
    hold off; grid on
    xlabel('FPR'); ylabel('TPR');
    title(sprintf('%s\nAUC=%.3f / %.3f', ...
        synth_suffix{j}(2:end), auc_roc(1,j), auc_roc(2,j)));
    legend({'Uncorrected','Corrected','Chance'}, 'Location','southeast');
    xlim([0 1]); ylim([0 1]);
end

%% Plot: PR (比较 reg vs non-reg)
figure('Color','w'); 
tiledlayout(1, numel(synth_suffix), 'Padding','compact','TileSpacing','compact');
for j = 1:n_syn
    nexttile;
    hold on;
    plot(pr_rec{1,j}, pr_prec{1,j}, 'LineWidth',1.2);
    plot(pr_rec{2,j}, pr_prec{2,j}, 'LineWidth',1.2);
    hold off; grid on
    xlabel('Recall'); ylabel('Precision');
    title(sprintf('%s\nAUC=%.3f / %.3f', ...
        synth_suffix{j}(2:end), auc_pr(1,j), auc_pr(2,j)));
    legend({'Uncorrected','Corrected'}, 'Location','southwest');
    xlim([0 1]); ylim([0 1]);
end


%% Optional: 打印 soft 相似度矩阵
disp('Soft cosine similarity (rows=reg, cols=synth):');
disp(soft_similarity);

function s = tern(c,a,b), if c, s=a; else, s=b; end, end


function G = make_graph(surf)
    v_hem = size(surf.vertices, 1);
    A = zeros(v_hem, v_hem);
    for face_idx = 1: size(surf.faces, 1)
        u = surf.faces(face_idx, 1);
        v = surf.faces(face_idx, 2);
        w = surf.faces(face_idx, 3);
        A(u, v) = node_distance(u, v, surf.vertices); A(v, u) = A(u, v);
        A(u, w) = node_distance(u, w, surf.vertices); A(w, u) = A(u, w);
        A(v, w) = node_distance(v, w, surf.vertices); A(w, v) = A(v, w);
    end
    G = graph(A);
end

function dist = node_distance(s, t, vertices)
    dist = sqrt(sum((vertices(s, :) - vertices(t, :)) .^ 2));
end