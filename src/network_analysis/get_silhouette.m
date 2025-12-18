%% [23 Jul 2025, @Penghui Du]: This code calculate silhouette score for given atlas.

% - all_subs_fc_parc
% - parcels_nomid

silhouette_avg_all = [];

for n_nets = 2: 8
    fprintf('---- Currently Evaluating: n_nets=%d\n', n_nets);
    atlas_name = [parcel_filestem '_' num2str(threshperc) '.louvian_thresh' num2str(threshold) '.' num2str(n_nets) 'nets.' num2str(n_iter) 'iters.dlabel.nii'];
    atlas = cifti_read(fullfile(deriv_dir, 'group_mapping', rel_path, atlas_name)).cdata;
    M = zeros(max(parcels_nomid), 1);  
    for parc_idx = 1: max(parcels_nomid)
        M(parc_idx) = mode(atlas(parcels_nomid == parc_idx));
    end
    silhouette_avg_all = [silhouette_avg_all, mean(silhouette(all_subs_fc_parc, M), 1)];
end