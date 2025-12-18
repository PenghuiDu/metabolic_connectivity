% [20 Jul 2025, @Penghui Du]: Created this code
%
% - rel_path
% - func_name
% - filt_append
% - ts_append
% - regress_append
% - parcel_filestem

rng(19260817);
cd (fullfile(deriv_dir, 'group_mapping', rel_path));
prefix = [func_name '.native_ds0.1' filt_append ts_append];
postfix = ['corr_of_fc.allgrads' regress_append '.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg'];   
for hem_idx = 1: 2
    bounds_name = [prefix '.' HEMS{hem_idx} '.' postfix '.dtseries.nii'];
    fprintf('---- Processing: %s\n', bounds_name);
    parcel_creator(bounds_name, HEMS{hem_idx}, threshperc, parcel_filestem)
end
parcel_l = gifti(fullfile([parcel_filestem '_L_' num2str(threshperc) '.func.gii']));
parcel_r = gifti(fullfile([parcel_filestem '_R_' num2str(threshperc) '.func.gii']));
parcel_l.cdata = norm_labels(parcel_l.cdata);
parcel_r.cdata = norm_labels(parcel_r.cdata);
n_parc_l = length(unique(parcel_l.cdata)) - 1;
parcel_r.cdata(parcel_r.cdata ~= 0) = parcel_r.cdata(parcel_r.cdata ~= 0) + n_parc_l;
parcels_withmid = int32(round([parcel_l.cdata; parcel_r.cdata]));
parcels_withmid(midwall_mask) = 0;
parcels_nomid = parcels_withmid(~midwall_mask);
parcels_cifti = create_cifti(parcels_withmid(~midwall_mask, :), ...
    'dense', 'both', valid_indices,...
    'labels', [], [], ns...
);
% parcels_cifti.diminfo{2}.maps.table(1) = struct('name', 'Boundaries', 'key', 1, 'rgba', [0.667, 0.667, 0.667, 1]');
for parcel_idx = 1: max(parcels_nomid)
    parcels_cifti.diminfo{2}.maps.table(parcel_idx) = struct('name', ['Parcel_' num2str(parcel_idx)], 'key', parcel_idx, 'rgba', [rand, rand, rand, 1]');
end

cifti_write(parcels_cifti, fullfile([parcel_filestem '_' num2str(threshperc) '.dlabel.nii']))
system(['rm -rf '  parcel_filestem '*.func.gii']);