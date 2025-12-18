%% [23 Jul 2025, @Penghui Du]: This code construct gradients for given 

% - all_subs_fc_parc: Parcellated FC for calculating gradients
% - parcels_withmid: Parcellation corresponding to input fc
% - rel_path: Relative path for saving gradients
% - parcel_filestem: 

% Construct the gradients
surf_lh = read_surface(fullfile(conte_dir, 'Conte69.L.very_inflated.32k_fs_LR.surf.gii'));
surf_rh = read_surface(fullfile(conte_dir, 'Conte69.R.very_inflated.32k_fs_LR.surf.gii'));

gm = GradientMaps();
gm = gm.fit(all_subs_fc_parc);

plot_hemispheres(-1 * gm.gradients{1}(:, 1:5),{surf_lh,surf_rh}, ...
             'parcellation', parcels_withmid, ...
             'labeltext',{'Gradient 1','Gradient 2', 'Gradient 3','Gradient 4', 'Gradient 5'});
cmap = slanCM('coolwarm');
cmap(1,:) = [0.78 0.78 0.78];    
colormap(cmap);

scree_plot(gm.lambda{1});
gradient_in_euclidean(gm.gradients{1}(:,1:2),{surf_lh,surf_rh}, parcels_withmid);

gradients_fsLR = zeros(v_hem*2, 5);
for parc_idx = 1: size(gm.gradients{1}, 1)
    for pc_idx = 1: 5
        gradients_fsLR(parcels_withmid == parc_idx, pc_idx) = gm.gradients{1}(parc_idx, pc_idx);
    end
end
cifti_write(create_cifti(gradients_fsLR(~midwall_mask, :), ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), fullfile(deriv_dir, 'group_mapping', rel_path, [parcel_filestem '.dw_gradients.dtseries.nii']));