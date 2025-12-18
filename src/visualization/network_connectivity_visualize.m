tcl = tiledlayout(1, 4);
for n_nets = [2, 3, 4, 6]
    nexttile(tcl);
    net_parc = cifti_read(['PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.regressed.to_fs_LR_32k.parcel_0.35.' num2str(n_nets) 'nets.10000iters.dlabel.nii']).cdata;
    M = zeros(max(parcels_nomid), 1);
    for parc_idx = 1:max(parcels_nomid)
        assert(all(net_parc(parcels_nomid == parc_idx) == mode(net_parc(parcels_nomid == parc_idx))));
        M(parc_idx) = mode(net_parc(parcels_nomid == parc_idx)) - 1;
    end
    new_order = [];
    partitions = [];
    for net_idx = 1: n_nets
        innet_new_order = find(M == net_idx);
        D = pdist(all_subs_fc_parc(innet_new_order, :), 'correlation');
        Z = linkage(D);
        leaf_order = optimalleaforder(Z, D);
        innet_new_order = innet_new_order(leaf_order);
        new_order = [new_order, innet_new_order'];
        partitions = [partitions, length(innet_new_order)];
    end
    X = all_subs_fc_parc;
    X = X(new_order, :);
    X = X(:, new_order);
    X = insert_line(X, partitions);
    h = imagesc(X); 
    axis square
    axis equal
    axis image
    set(h, 'AlphaData', ~isnan(X))
    colorbar;
    colormap(slanCM('coolwarm'))
    clim([-0.07, 0.07]);
    title(num2str(n_nets, '%d Networks'));
end

x = [...
    cifti_read('PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata;
    cifti_read('PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata;  
];
size(x);

y = [...
    cifti_read('PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata;
    cifti_read('PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata;  
];
size(y);
%%
bounds_overlay = zeros(size(x));
bounds_overlay(x > 0.2) = 1;
bounds_overlay(y > 0.2) = 2;
bounds_overlay((x > 0.2) & (y > 0.2)) = 3;

% Create network labels and save results
bounds_overlay_cifti = create_cifti(bounds_overlay, ...
    'dense', 'both', valid_indices,...
    'labels', [], []...
);
bounds_overlay_cifti.diminfo{2}.maps.table(1) = struct('name', 'Reprod 1 Outlines', 'key', 1, 'rgba', [1, 0, 0, 1]');
bounds_overlay_cifti.diminfo{2}.maps.table(2) = struct('name', 'Reprod 2 Outlines', 'key', 2, 'rgba', [0, 0.7, 0.1, 1]');
bounds_overlay_cifti.diminfo{2}.maps.table(3) = struct('name', 'Overlap', 'key', 3, 'rgba', [1, 1, 0, 1]');

cifti_write(bounds_overlay_cifti, 'bounds_overlap.fPER_Reprod1_vs_Reprod2_regressed.dlabel.nii');