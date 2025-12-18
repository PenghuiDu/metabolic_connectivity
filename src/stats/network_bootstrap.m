%% Load data of all subjects
set_up;
ts_smooth = 4.25;
filt_time = -1;
do_regress = true;
figure;
% func_name = 'prec_V4d_compcorr';
% rel_path = 'BOLD/all_ses';
func_name = 'PVC.excl30.dr3';
rel_path = 'fPET/PVC.excl30.dr3';
get_appends;
save_path = rel_path;
load_all_subs_data;
parcel_filestem = [func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel'];
generate_parcels;
all_subs_fc_parc = get_parcellated_fc(all_subs_data, parcels_nomid);

%% Load 2-8 Network Parcellations
n_bootstrap = 2000;
n_parcels = max(parcels_nomid);
silhouette_real = zeros(7, 1);
silhouette_bootstrap = zeros(7, n_bootstrap);
for n_net = 2: 8
    net_label = cifti_read([func_name '.native_ds0.1' filt_append ts_append regress_append '.to_fs_LR_32k.parcel_0.35.' num2str(n_net) 'nets.10000iters.dlabel.nii']).cdata;
    M_real = zeros(n_parcels, 1);  
    for parc_idx = 1: n_parcels
        M_real(parc_idx) = mode(net_label(parcels_nomid == parc_idx));
    end
    silhouette_real(n_net-1) = mean(silhouette(all_subs_fc_parc, M_real));
    % Generate boostrap data
    for iter = 1: n_bootstrap
        silhouette_bootstrap(n_net-1, iter) = mean(silhouette(all_subs_fc_parc, M_real(randperm(length(M_real)))));
    end
end

%% ===== Plot silhouette (real vs bootstrap) =====
nets = 2:8;
figure('Color','w'); hold on;

xgap = 1.2;
jit  = 0.05;
colors_boot = [17/255.0, 113/255.0, 190/255.0];

xticks_vals = zeros(numel(nets),1);

for k = 1:numel(nets)
    i = nets(k);
    x0 = k*xgap;
    xticks_vals(k) = x0;

    bs = silhouette_bootstrap(k,:);   % bootstrap 分布
    real_val = silhouette_real(k);

    n  = numel(bs);
    mu = mean(bs);
    lo = prctile(bs,2.5);
    hi = prctile(bs,97.5);

    % 经验双侧 p 值
    % size(bs)
    % real_val
    p_upper = (sum(bs >= real_val)+1)/(n+1);
    p_lower = (sum(bs <= real_val)+1)/(n+1);
    p = 2*min(p_upper,p_lower); p = min(p,1);
    % 散点
    x_scatter = x0 + (rand(n,1)-0.5)*2*jit;
    scatter(x_scatter, bs, 8, 'filled', ...
        'MarkerFaceColor',colors_boot, 'MarkerEdgeColor','none', ...
        'MarkerFaceAlpha',0.1);

    % 均值 ± 95% CI
    errorbar(x0, mu, mu-lo, hi-mu, 'o', ...
        'LineWidth',1.5,'CapSize',10, ...
        'Color',[0, 0, 0],'MarkerFaceColor',[0, 0, 0],'MarkerEdgeColor','w');

    % 真实值
    plot(x0, real_val, 'O', 'MarkerSize',9, ...
        'MarkerEdgeColor',colors_boot,'MarkerFaceColor',colors_boot);

    % 显著性标注
    y_top = max([hi, real_val]) + 0.02*range([bs real_val]);
    if p < 0.001; stars = '***';
    elseif p < 0.01; stars = '**';
    elseif p < 0.05; stars = '*';
    else; stars = 'n.s.';
    end
    text(x0, y_top, sprintf('%s',stars), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontSize',9,'Color',[0.2 0.2 0.2]);

end

plot(xticks_vals, silhouette_real,'--','Color',[0 0 0],'LineWidth',1.5);
xlim([min(xticks_vals)-xgap*0.6, max(xticks_vals)+xgap*0.6]);
set(gca,'XTick',xticks_vals,'XTickLabel',string(nets), ...
    'TickDir','out','Box','off');
xlabel('Number of networks');
ylabel('Mean silhouette value');
title('Network parcellation: real vs bootstrap');

% 简单图例
plot(nan,nan,'o','MarkerFaceColor',colors_boot,'MarkerEdgeColor','w'); hold on;
plot(nan,nan,'p','MarkerSize',9,'MarkerEdgeColor',[0.75 0 0],'MarkerFaceColor',[1 0.3 0.3]);
legend({'Bootstrap samples','Bootstrap mean±95% CI','Real'},'Location','best');

%%
