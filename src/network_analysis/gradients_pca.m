%% [23 Jul 2025, @Penghui Du]: This code construct gradients for given 

% - all_subs_fc_parc: Parcellated FC for calculating gradients
% - parcels: Parcellation corresponding to input fc

[coeff,score,latent,tsquared,explained,mu] = pca(all_subs_fc_parc');
plot(0:size(explained, 1), [0 cumsum(explained)']);
xlim([0, 10]);
grid on;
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
    fullfile(data_dir, [parcel_filestem '_' num2str(threshperc) '.PCs_24subs.dtseries.nii'])...
)