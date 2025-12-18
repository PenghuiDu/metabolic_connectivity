%% [23 Jul 2025, @Penghui Du]: This code performs community detection using Von Mises-Fisher Clustering

% - all_subs_fc_parc: parcellated connectivity matrix for community detection
% - n_net: the numbers of networks expected
% - threshold_list: whether to perform / what percentage of thresholding to perform
% - rel_path: relative path to save results
% - parcels_with_mid


allsub_data_parc_norm = bsxfun(@minus, all_subs_fc_parc, mean(all_subs_fc_parc, 2));
clustered = direcClus_fix_bessel_bsxfun(allsub_data_parc_norm, n_nets, size(allsub_data_parc_norm, 2) - 1, 1000, 0, 0, 0, 1e-4, 1, 100, 1); 
M = clustered.clusters;

new_labels = int32(zeros(v_hem * 2, 1));
for parc_idx = 1: size(parcels_with_mid, 1)
    new_labels(parcels_mask == parcels_with_mid(parc_idx)) = M(parc_idx);
end    
[new_labels, ~, n_overlap] = CBIG_HungarianClusterMatch(rsn_atlas_labels, new_labels, true);

% Create network labels and save results
rsn_labels_cifti = create_cifti(new_labels(~midwall_mask), ...
    'dense', 'both', valid_indices,...
    'labels', [], []...
);
rsn_labels_cifti.diminfo{2}.maps.table(1) = struct('name', 'Boundaries', 'key', 0, 'rgba', [0.667, 0.667, 0.667, 1]');
for net_idx = 1: n_nets
    rsn_labels_cifti.diminfo{2}.maps.table(net_idx + 1) = struct('name', rsn_atlas_names{net_idx}, 'key', net_idx, 'rgba', rsn_atlas_colors(net_idx, :)');
end
save_dir = fullfile(deriv_dir, 'group_mapping', rel_path);
cifti_write(rsn_labels_cifti, [save_dir '/' parcel_filestem '.vmf.' net_type '.dlabel.nii']);
