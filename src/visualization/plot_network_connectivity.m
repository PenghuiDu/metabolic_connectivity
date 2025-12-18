%% [25-Mar-2025 @Penghui]: Show data parcellated into Glasser 2016 atlas, 
%  and sort parcels according to Yeo 7 networks.

function plot_network_connectivity(all_subs_data, parcels_nomid, networks_nomid)
    
    n_parc = max(parcels_nomid, [], "all");
    n_nets = max(networks_nomid, [], "all");

    parcels_netidx = zeros(n_parc, 1);
    for parc_idx = 1: 360
        parcels_netidx(parc_idx) = mode(networks_nomid(parcels_nomid == parc_idx));
    end
    parcels_new_order = [];
    parcels_nvoxel_net = [];
    for net_idx = 1: n_nets
        parcels_new_order = [parcels_new_order, find(parcels_netidx == net_idx)'];
        parcels_nvoxel_net = [parcels_nvoxel_net, nnz(parcels_netidx == net_idx)];
    end
    
    n_parcs = sum(parcels_nvoxel_net);
    all_subs_data_parc = zeros(n_parcs, size(all_subs_data, 2));
    for parc_idx = 1: n_parcs
        all_subs_data_parc(parc_idx, :) = mean(all_subs_data(parcels_nomid == parcels_new_order(parc_idx), :), 1);
    end
    all_subs_fc_parc = calculate_fc(all_subs_data_parc, []);
    all_subs_fc_parc(logical(eye(size(all_subs_fc_parc)))) = 0;
    img_ = insert_line(all_subs_fc_parc, parcels_nvoxel_net);
    h = imagesc(img_); 
    axis square
    axis equal
    axis image
    set(h, 'AlphaData', ~isnan(img_))
    title('')
    colorbar;

end
