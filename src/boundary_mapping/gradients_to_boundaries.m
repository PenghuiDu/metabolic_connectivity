% ---- [02/01/2023 @Penghui Du] Created this code. 
% 
%    This function calculates boundary maps from gradients.
%    [Important]: This function assumes that parpool is already started.
%    
%    - sub_name: name of given subject. (e.g., 'sub01')
%    - rel_path: relative path to the functional data. (e.g., 'BOLD/run01', 'fPET')
%    - grads_prefix: prefix name of input gradients
%    - grads_postfix: postfix name of input gradients
%    - do_group_mapping (true/false): whether to perform group level or individual level mapping.
%    - on_fsLR (true/false): whether to analyze on fs_LR_32k or individual surface space

if do_group_mapping
    data_dir = fullfile(deriv_dir, 'group_mapping');
else
    data_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
end

% Load surfaces needed for analysis
if on_fsLR
    set_up;
    surfs_dir = conte_dir;
else
    surfs_dir = fullfile(deriv_dir, 'freesurfer', sub_name, 'surf');
    load_subj_surface;
end
cd(fullfile(data_dir, rel_path));

% Start analysis
for hem_idx = 1: 2

    if on_fsLR
        surf_dir = fullfile(surfs_dir, ['Conte69.' HEMS{hem_idx} '.midthickness.32k_fs_LR.surf.gii']);
    else
        surf_dir = fullfile(surfs_dir, [hems_h{hem_idx} '.midthickness_ds' d_fac '.surf.gii']);
    end

    % Smoothing gradients before edge detection
    disp('---- Smoothing local gradients')
    grads_name = [grads_prefix '.' HEMS{hem_idx} '.' grads_postfix];
    grads_smooth_name = [grads_name '.smooth' num2str(grad_smooth)];
    system(['wb_command -cifti-smoothing ' ...
        grads_name '.dconn.nii ' ...
        num2str(grad_smooth) ' 0 ROW ' ...
        grads_smooth_name '.dconn.nii' ...
        ' -' hems_full{hem_idx} '-surface ' surf_dir]);
    
    % Load smoothed gradients and calculate average (Just for visualization)
    grads_smooth_cifti = cifti_read([grads_smooth_name '.dconn.nii']);
    grads_smooth_avg_cifti = create_cifti(mean(grads_smooth_cifti.cdata, 1)', ...
        'dense', HEMS{hem_idx}, valid_indices(hem_idx), ...
        'series', [], [], ns ...
    );
    cifti_write(grads_smooth_avg_cifti, [grads_smooth_name '.avg.dtseries.nii']);
    
    % Boundary mapping
    disp('---- Calculating boundary maps')
    if ~on_fsLR
        neighbors = get_neighbors(fullfile(surfs_dir, [hems_h{hem_idx} '.midthickness_ds' d_fac]), ns{hem_idx});
    end
    % get local minima of each smoothed gradient map
    fullgrads_smooth = zeros(ns{hem_idx}, n_nomid_hems{hem_idx});
    fullgrads_smooth(~midwall_masks{hem_idx}, :) = grads_smooth_cifti.cdata';
    
    % get local minima of each smoothed gradient map
    fullgrads_nomid = fullgrads_smooth;
    fullgrads_nomid(midwall_masks{hem_idx}, :) = 1000;    
    minimametrics = metric_minima_all(fullgrads_nomid, 3, neighbors);
    bounds = watershed_algorithm_all_par(fullgrads_smooth, minimametrics, 200, 1, neighbors);
    
    % average across boundary maps and save
    bounds_avg = mean(bounds==0, 2);
    cifti_write(create_cifti(bounds_avg(~midwall_masks{hem_idx}), ...
        'dense', HEMS{hem_idx}, valid_indices(hem_idx), ...
        'series', [], [], ns ...
    ), [grads_smooth_name '.watershed_edges_avg.dtseries.nii']);
    
end