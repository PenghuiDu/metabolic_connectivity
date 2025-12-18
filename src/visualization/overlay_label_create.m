%% Build up graphs for surfaces
surf_lh = gifti(fullfile(conte_dir, 'Conte69.L.midthickness.32k_fs_LR.surf.gii'));
surf_rh = gifti(fullfile(conte_dir, 'Conte69.L.midthickness.32k_fs_LR.surf.gii'));

G_lh = make_graph(surf_lh);
G_rh = make_graph(surf_rh);

D_lh = distances(G_lh);
D_rh = distances(G_rh);

%% Calculate Boundaries of Schaefer Atlas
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

schaefer_outline = [schaefer_outline_lh; schaefer_outline_rh];
cifti_write(...
    create_cifti(schaefer_outline(~midwall_mask), ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), fullfile(deriv_dir, 'group_mapping', 'Synthetic', 'Schaefer2018_100Parcels_7Networks_order_outline.dtseries.nii'));


%% Synthetic Boundaries Overlay
cd(fullfile(deriv_dir, 'group_mapping', 'Synthetic'))
snr_append_list = {'', '.SNR1', '.SNR0.1', '.SNR0.05', '.rand_phase1'};
prefix = 'Synth_Schaefer_100Parcels_7Networks';
postfix = '.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg';
regress_append_list = {'', '.regressed'};
schaefer_outline_nomid = cifti_read(fullfile(deriv_dir, 'group_mapping', 'Synthetic', 'Schaefer2018_100Parcels_7Networks_order_outline.dtseries.nii')).cdata;

for regress_append_ = regress_append_list
    regress_append = regress_append_{1};
    for snr_append_ = snr_append_list
        snr_append = snr_append_{1};
        bounds = [
            cifti_read([prefix snr_append '.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads' regress_append postfix '.dtseries.nii']).cdata; ...
            cifti_read([prefix snr_append '.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads' regress_append postfix '.dtseries.nii']).cdata 
        ];
        bounds_overlay = zeros(size(bounds));
        bounds_overlay(schaefer_outline_nomid ~= 0) = 1;
        bounds_overlay(bounds > 0.2) = 2;
        bounds_overlay((schaefer_outline_nomid ~= 0) & (bounds > 0.2)) = 3;
    
        % Create network labels and save results
        bounds_overlay_cifti = create_cifti(bounds_overlay, ...
            'dense', 'both', valid_indices,...
            'labels', [], []...
        );
        bounds_overlay_cifti.diminfo{2}.maps.table(1) = struct('name', 'Schaefer 100 Outline', 'key', 1, 'rgba', [1, 0, 0, 1]');
        bounds_overlay_cifti.diminfo{2}.maps.table(2) = struct('name', 'Boundaries', 'key', 2, 'rgba', [0, 0.7, 0.1, 1]');
        bounds_overlay_cifti.diminfo{2}.maps.table(3) = struct('name', 'Overlap', 'key', 3, 'rgba', [1, 1, 0, 1]');
   
        cifti_write(bounds_overlay_cifti, ['bounds_overlap.' prefix snr_append '.native_ds0.1.ts_smooth4.25.corr_of_fc.allgrads' regress_append postfix '.dlabel.nii']);
    end
end

%% fPET vs. fMRI Boundaries Overlay

cd(fullfile(deriv_dir, 'group_mapping', 'fPET', 'PVC.excl30.dr3'))
fpet_bounds = [...
    cifti_read('PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata;...
    cifti_read('PVC.excl30.dr3.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata;
];

cd(fullfile(deriv_dir, 'group_mapping', 'BOLD', 'all_ses'))
bold_bounds = [...
    cifti_read('prec_V4d_compcorr.native_ds0.1.L.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata; ...
    cifti_read('prec_V4d_compcorr.native_ds0.1.R.corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii').cdata
];

cd(fullfile(deriv_dir, 'group_mapping'))
bounds_overlay = zeros(size(bounds));
bounds_overlay(bold_bounds > 0.2) = 1;
bounds_overlay(fpet_bounds > 0.2) = 2;
bounds_overlay((bold_bounds > 0.2) & (fpet_bounds > 0.2)) = 3;

% Create network labels and save results
bounds_overlay_cifti = create_cifti(bounds_overlay, ...
    'dense', 'both', valid_indices,...
    'labels', [], []...
);
bounds_overlay_cifti.diminfo{2}.maps.table(1) = struct('name', 'BOLD Outlines', 'key', 1, 'rgba', [1, 0, 0, 1]');
bounds_overlay_cifti.diminfo{2}.maps.table(2) = struct('name', 'fPET Outlines', 'key', 2, 'rgba', [0, 0.7, 0.1, 1]');
bounds_overlay_cifti.diminfo{2}.maps.table(3) = struct('name', 'Overlap', 'key', 3, 'rgba', [1, 1, 0, 1]');

cifti_write(bounds_overlay_cifti, 'bounds_overlap.BOLD_vs_fPET_regressed.dlabel.nii');
