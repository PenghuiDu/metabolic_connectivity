% ---- [14 Jul 2025, @Penghui Du]: Merged codes for creating and preprocessing synthetic dataset

% set_up;

for sub_name_ = sub_name_list
    %%
    rel_path = 'Synthetic';
    sub_name = sub_name_{1};

    disp(['---- Generating Synthetic Dataset for ' sub_name]);
    disp('    ---- 1. Loading and resampling schaefer atlas');

    % Creating directory
    sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
    if ~exist(fullfile(sub_dir, 'Synthetic'), 'dir')
        mkdir(fullfile(sub_dir, 'Synthetic'));
    end
    cd(fullfile(sub_dir, 'Synthetic'));
    
    % Start resampling parcellation to fmri space
    parc_subj = fullfile(sub_dir, 'Synthetic', 'Schaefer2018_100Parcels_7Networks_order.nii.gz');
    if ~exist(parc_subj, 'file')
        
        % Prepare T1w data
        t1_mgz = fullfile(deriv_dir, 'freesurfer', sub_name, 'mri', 'T1.mgz');
        t1_nii = fullfile(deriv_dir, 'freesurfer', sub_name, 'mri', 'T1.nii.gz');
        system(['mri_convert ' t1_mgz ' ' t1_nii]);

        % Prepare fMRI data
        system(['fslmaths ' fullfile(sub_dir, 'BOLD', 'run01', 'prec_V4d.nii.gz') ' -Tstd ' fullfile(sub_dir, 'BOLD', 'run01', 'prec_V4d_std.nii.gz')]);
        epi_nii = fullfile(sub_dir, 'BOLD', 'run01', 'prec_V4d_std.nii.gz');
        register_dat = fullfile(sub_dir, 'BOLD', 'run01', 'register_std.dat');
        copyfile(register_dat, fullfile(sub_dir, 'Synthetic'));
        
        % Prepare parcellation
        mni152 = fullfile('$HOME', 'fsl', 'data', 'standard', 'MNI152_T1_1mm.nii.gz');
        parc_mni = fullfile(work_dir, 'utils', 'Schaefer2018_LocalGlobal', 'Parcellations', 'MNI', 'Schaefer2018_100Parcels_7Networks_order_FSLMNI152_1mm.nii.gz');

        % MNI152 1mm => Individual Space
        parc_subj_t1 = fullfile(sub_dir, 'Synthetic', 'Schaefer2018_100Parcels_7Networks_order_T1.nii.gz');
        system(sprintf('flirt -in %s -ref %s -omat mni2sub_affine.mat -dof 12', mni152, t1_nii));
        system(sprintf('flirt -in %s -ref %s -applyxfm -init mni2sub_affine.mat -out %s -interp nearestneighbour', parc_mni, t1_nii, parc_subj_t1));
        
        % Individual T1 => fMRI Space
        system(sprintf('tkregister2 --mov %s --targ %s --reg %s --fslregout epi2t1.mat --noedit', epi_nii, t1_nii, register_dat));
        system('convert_xfm -omat t12epi.mat -inverse epi2t1.mat');
        system(sprintf('flirt -in %s -ref %s -applyxfm -init t12epi.mat -out %s -interp nearestneighbour', parc_subj_t1, epi_nii, parc_subj));
        system(['rm -rf ' parc_subj_t1]);
    end
    

    disp('    ---- 2. Generating synthetic data');
    wpc = 0.6;  % wpc: within parcel connectivity
    wnc = 0.3;  % wnc: within network connectivity
    non_brain_amp = 0.1;   % Amplitude of non-brain noise
    t_synth = 237;  % T_sham: time_points of synthetic data
    schaefer_100_hdr = spm_vol(parc_subj);
    schaefer_100 = spm_read_vols(schaefer_100_hdr);  % Index range: 0-100, each index for a parcel
    brain_mask = schaefer_100 ~= 0;
    brain_mask_idx = find(brain_mask);
    n_voxel = length(brain_mask_idx);
    schaefer_100_masked = schaefer_100(brain_mask);
    net_partitions = [9, 6, 8, 7, 3, 4, 13, 8, 8, 7, 5, 2, 9, 11];  % 100 parcels, each parcel belong to a network
    net_partitions_cumsum = cumsum(net_partitions);
    parc_net = zeros(100, 1);
    for parc_idx = 1: 100
        fprintf('        ---- Parcel %d: %d Voxels (%.2f%%)\n', parc_idx, nnz(schaefer_100 == parc_idx), nnz(schaefer_100 == parc_idx) / n_voxel * 100);
        parc_net(parc_idx) = find(net_partitions_cumsum >= parc_idx, 1, 'first');
        if parc_net(parc_idx) > 7
            parc_net(parc_idx) = parc_net(parc_idx) - 7;
        end
    end


    disp('    ---- 3. Calculating Ideal voxel-wise FC');
    ideal_voxel_fc = zeros(n_voxel);
    for parc_idx_i = 1: 100
        for parc_idx_j = 1: 100
            parc_i_voxels = find(schaefer_100_masked == parc_idx_i);
            parc_j_voxels = find(schaefer_100_masked == parc_idx_j);
            if parc_idx_i == parc_idx_j
                cur_fc = wpc;
            elseif parc_net(parc_idx_i) == parc_net(parc_idx_j)
                cur_fc = wnc;
            else
                continue;
            end
            for vi_idx = 1: length(parc_i_voxels)
                for vj_idx = 1: length(parc_j_voxels)
                    vi = parc_i_voxels(vi_idx);
                    vj = parc_j_voxels(vj_idx);
                    if vi == vj
                        ideal_voxel_fc(vi, vj) = 1;
                    else
                        ideal_voxel_fc(vi, vj) = cur_fc;
                    end
                end
            end
        end
    end
    ideal_voxel_fc(eye(size(ideal_voxel_fc)) == 1) = 1;


    disp('    ---- 4. Create a new order (for better visualizing connectivity matrix!)')
    net_order = [];
    for net_idx = 1: 7
        parcs = find(parc_net == net_idx)';
        for parc = parcs
            net_order = [net_order, find(schaefer_100_masked == parc)'];
        end
    end


    disp('    ---- 5. Apply Cholesky decomposition to generate synthetic data with correlated pattern')
    rng(19260817);
    L = chol(ideal_voxel_fc, 'lower');
    white_noise = wgn(n_voxel, t_synth, 0);
    synth = L * white_noise;
    synth = synth / rms(synth, "all");
    fc_synth = corrcoef(synth');


    disp('    ---- 6. (Optional) Visualize connectivity of ideal data and synthetic data')
    
    % subplot(1, 2, 1);
    % imshow(reorder_mat(ideal_voxel_fc, net_order), []);
    % title({'Ideal Connectivity', '(Voxel Wise, Original)'})
    % colormap(slanCM('coolwarm'));
    % colorbar;
    % 
    % subplot(1, 2, 2);
    % x = reorder_mat(fc_synth, net_order);
    % x = reorder_mat(corrcoef(synth_w_noise'), net_order);
    % imshow(x(1:2:end, 1:2:end), []);
    % clim([0, 0.2]);
    % colormap('parula')
    % colorbar;
    %%
    x = reorder_mat(fc_synth, net_order);
    imshow(x(1:2:end, 1:2:end), []);
    clim([-0.601, 0.601]);
    colormap(slanCM('coolwarm'))
    colorbar;
%%
    synth_rand_phase = phase_randomization(synth);
    synth_rand_phase = synth_rand_phase / rms(synth_rand_phase, "all");

    x = reorder_mat(corrcoef(synth_rand_phase'), net_order);
    imshow(x(1:2:end, 1:2:end), []);
    clim([-0.101, 0.101]);
    colormap(slanCM('coolwarm'))
    colorbar;
    %%
    volume_name = 'Synth_Schaefer_100Parcels_7Networks';
    synth_vol = func_ind2vol(synth, schaefer_100, brain_mask, non_brain_amp);
    nii4dw(synth_vol, schaefer_100_hdr, volume_name);
    individual_vol_to_individual_surf;
    system(['rm -rf ' volume_name '.nii.gz']);


    disp('    ---- 7. Adding Different Levels of White Gaussian Noise')
    
    % The SNR here is in ratio (A_signal / A_noise)
    SNR_list = [1, 0.1, 0.05, 0.01];
    rng(19260817);

    for SNR = SNR_list
        disp(['        ---- SNR = ' num2str(SNR)])

        % Generate white gaussian noise
        volume_name = ['Synth_Schaefer_100Parcels_7Networks.SNR' num2str(SNR)];
        white_noise = wgn(size(synth, 1), size(synth, 2), 0);
        synth_w_noise = SNR * synth + white_noise;
        synth_w_noise = synth_w_noise / rms(synth_w_noise, "all");
        synth_vol = func_ind2vol(synth_w_noise, schaefer_100, brain_mask, non_brain_amp);
        nii4dw(synth_vol, schaefer_100_hdr, volume_name);
        individual_vol_to_individual_surf;
        system(['rm -rf ' volume_name '.nii.gz']);
    end


    disp('    ---- 8. Generating Random Phased Data')
    volume_name = 'Synth_Schaefer_100Parcels_7Networks.rand_phase1';
    synth_rand_phase1 = get_synth_data(1:10, synth, schaefer_100_hdr, brain_mask, non_brain_amp, volume_name, sub_name, rel_path);
    %%
    load_subj_surface;
    cifti_write( ...
        create_cifti(synth_rand_phase1(~midwall_mask, :), ...
            'dense', 'both', valid_indices, ...
            'series', [], [], ns ...
        ), [volume_name '.native_ds0.1.dtseries.nii'] ...
    );

    volume_name = 'Synth_Schaefer_100Parcels_7Networks.rand_phase2';
    synth_rand_phase2 = get_synth_data(11:20, synth, schaefer_100_hdr, brain_mask, non_brain_amp, volume_name, sub_name, rel_path);
    load_subj_surface;
    cifti_write( ...
        create_cifti(synth_rand_phase2(~midwall_mask, :), ...
            'dense', 'both', valid_indices, ...
            'series', [], [], ns ...
        ), [volume_name '.native_ds0.1.dtseries.nii'] ...
    );

end

function synth_rand_all = get_synth_data(seeds, synth, schaefer_100_hdr, brain_mask, non_brain_amp, volume_name_orig, sub_name, rel_path)
    schaefer_100 = spm_read_vols(schaefer_100_hdr); 
    for run_idx = 1: 10
        rng(seeds(run_idx)); 
        volume_name = [volume_name_orig '_seed' num2str(seeds(run_idx))];
        synth_rand_phase = phase_randomization(synth);
        synth_rand_phase = synth_rand_phase / rms(synth_rand_phase, "all");
        synth_rand_phase_vol = func_ind2vol(synth_rand_phase, schaefer_100, brain_mask, non_brain_amp);
        nii4dw(synth_rand_phase_vol, schaefer_100_hdr, volume_name);
        individual_vol_to_individual_surf;
        if run_idx == 1
            synth_rand_all = cifti_read([volume_name '.native_ds0.1.dtseries.nii']).cdata;
        else
            synth_rand_all = [synth_rand_all, cifti_read([volume_name '.native_ds0.1.dtseries.nii']).cdata];
        end
    end
    system('rm -rf *_seed*');
end

function func_vol = func_ind2vol(func_ind, schaefer_100, brain_mask, non_brain_amp)
    % Convert 2D functional data to 4D volume form
    T = size(func_ind, 2);
    func_vol = zeros([size(schaefer_100), size(func_ind, 2)]);
    for t = 1: T
        cur_frame = zeros(size(schaefer_100));
        cur_frame(brain_mask) = func_ind(:, t);
        cur_frame(~brain_mask) = non_brain_amp * wgn(nnz(~brain_mask), 1, 0);
        func_vol(:, :, :, t) = cur_frame;
    end
end


% %% 
%     %%
%     SNR_list = {'_SNR4', '_SNR1', '_SNR0.25', '_SNR0.125', '_SNR-1'};
%     rel_path = 'Schaefer-Colored-Noise';
%     for snr = snr_list
%         func_name_ = '.L.corr_of_fc.allgrads.dconn.nii';
%         sub_list_full = 1: 27;
%         sub_list_full(24) = [];
%         first_dconn = true;
%         rel_path = ['fPET/' func_name_];
%         for sub_idx = sub_list
%             fprintf('---- Subject %d, file_name = %s\n', sub_idx, func_name_);
%             if sub_idx == 24
%                 continue
%             end
%             sub_name = num2str(sub_idx, 'sub%02d');
%             sub_read_dir = fullfile(data_read_dir, sub_name);
%             sub_save_dir = fullfile(data_save_dir, sub_name);
%             % Merge two hemispheres of gradients
%             fprintf('---- Merging Gradients...\n');
%             prefix = ['Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3_SNR-1.native_ds0.1.ts_smooth4.25'];
%             postfix = 'corr_of_fc.allgrads.regressed_whole';
%             fname_l = [prefix '.L.' postfix];
%             fname_r = [prefix '.R.' postfix];
%             fname_o = [prefix '.' postfix];
%             dconn_merge;
%             % Resample smoothed gradients to fs_LR_32k
%             fprintf('---- Resampling Gradients to fs_LR_32k...\n');
%             dconn_name = fname_o;
%             specify_out = '~/MC_temp/grads_temp_PET.dconn.nii';
%             individual_dconn_to_fsLR;
%             system(['rm -rf ' fullfile(sub_save_dir, rel_path, [fname_o '.dconn.nii'])]);
%             % Calculate group_averaged, resampled gradients
%             set_up; % Make sure to use midwall mask of fs_LR_32k
%             grads_cur_subj = cifti_read(specify_out);
%             if first_dconn == true
%                 grads_group_average = grads_cur_subj.cdata(~midwall_mask, ~midwall_mask) / length(sub_list);
%                 first_dconn = false;
%             else
%                 grads_group_average = grads_group_average + grads_cur_subj.cdata(~midwall_mask, ~midwall_mask) / length(sub_list);
%             end
%         end
%         clear specify_out
%         % ----------------------------------------------------------------------- %
%         rel_path = 'fPET/reproducibility_test/PVC.excl30.dr3.grads_regressed_whole';
%         % Save the group-avergaed gradients
%         set_up;
%         prefix = [func_name_ '.native_ds' d_fac sham_append filt_append ts_append];
%         postfix = 'corr_of_fc.allgrads.to_fs_LR_32k';
%         data_group_dir = fullfile(data_save_dir, 'group_level', rel_path);
%         cd(data_group_dir);
%         grads_group_average_l = grads_group_average(1:n_lh_nomid, 1:n_lh_nomid);
%         grads_group_average_r = grads_group_average(n_lh_nomid+1:end, n_lh_nomid+1:end);
%         cifti_write(create_cifti(grads_group_average_l, ...
%             'dense', 'L', valid_indices(1), ...
%             'dense', 'L', valid_indices(1), ns ...
%             ), ['all_sub_avg.' prefix '.L.' postfix '.dconn.nii']);
%         cifti_write(create_cifti(grads_group_average_r, ...
%             'dense', 'R', valid_indices(2), ...
%             'dense', 'R', valid_indices(2), ns ...
%             ), ['all_sub_avg.' prefix '.R.' postfix '.dconn.nii']);
%         % ----------------------------------------------------------------------- %
%     end
%     %%
% 
%     set_up
%     clc
%     sub_idx = 27
%     rel_path = 'Schaefer-Colored-Noise';
%     fname = ['Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3' snr_append{1}];
%     func_name = [fname '.native_ds' d_fac];
%     sub_name = num2str(sub_idx, 'sub%02d');
%     sub_read_dir = fullfile(data_read_dir, sub_name);
%     sub_save_dir = fullfile(data_save_dir, sub_name);
%     cd(fullfile(data_save_dir, sub_name, rel_path));
%     fprintf('---- Processing: %s (%s)\n', sub_name, func_name);
%     if ~exist([func_name '.dtseries.nii'], "file")
%         system('cp ../BOLD/run01/register_std.dat .');
%         individual_vol_to_individual_surf;
%     end
%     cd([sub_save_dir '/' rel_path]);
%     boundary_mapping;
%     system('rm -rf *corr_of_fc.dconn.nii');
%     surfs_dir = fullfile(sub_save_dir, 'surf');
%     midwall_mask_cifti = cifti_read(fullfile(surfs_dir, 'medial_wall.dtseries.nii'));
%     midwall_mask = midwall_mask_cifti.cdata > 0.9;
%     n_lh = midwall_mask_cifti.diminfo{1}.models{1}.numvert;
%     n_rh = midwall_mask_cifti.diminfo{1}.models{2}.numvert;
%     ns = {n_lh, n_rh};
%     hem_indices = {1:n_lh, n_lh+1: n_lh+n_rh};
%     n_lh_nomid = sum(~midwall_mask(hem_indices{1}));
%     n_rh_nomid = sum(~midwall_mask(hem_indices{2}));
%     n_nomid_hems = {n_lh_nomid, n_rh_nomid};
%     hem_indices_nomid = {1:n_lh_nomid, n_lh_nomid+1: n_lh_nomid+n_rh_nomid};
%     midwall_masks = {midwall_mask(hem_indices{1}), midwall_mask(hem_indices{2})};
%     valid_indices = {find(~midwall_mask(hem_indices{1})) - 1, find(~midwall_mask(hem_indices{2})) - 1};
%     cd([sub_save_dir '/' rel_path]);
%     fpet_grads_lh = cifti_read(fullfile(['Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3' snr_append{1} '.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads.dconn.nii'])).cdata;
%     fpet_grads_rh = cifti_read(fullfile(['Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3' snr_append{1} '.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads.dconn.nii'])).cdata;
%     % Read rand_phase grads
%     disp('---- Reading Random Phase Gradients...');
%     rand_grads_lh = cifti_read(fullfile('Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3_SNR-1.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads.dconn.nii')).cdata;
%     rand_grads_rh = cifti_read(fullfile('Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3_SNR-1.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads.dconn.nii')).cdata;
%     % [Linear & No Intercept] Regress the whole matrix
%     disp('---- Regressing Gradients...')
%     coeff = sum(fpet_grads_lh .* rand_grads_lh, "all") ./ sum(rand_grads_lh .* rand_grads_lh, "all");
%     fpet_grads_regressed_lh = fpet_grads_lh - rand_grads_lh .* coeff;
%     grads_lh_name = ['Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3' snr_append{1} '.native_ds0.1.ts_smooth4.25.L.corr_of_fc.allgrads.regressed_whole.dconn.nii'];
%     cifti_write(create_cifti(fpet_grads_regressed_lh, ...
%         'dense', 'L', valid_indices(1),...
%         'dense', 'L', valid_indices(1), ns...
%         ), grads_lh_name);
%     coeff = sum(fpet_grads_rh .* rand_grads_rh, "all") ./ sum(rand_grads_rh .* rand_grads_rh, "all");
%     fpet_grads_regressed_rh = fpet_grads_rh - rand_grads_rh .* coeff;
%     grads_rh_name = ['Sham.Schaefer_100Parcels_7Networks_FSLMNI152_1mm_ds3' snr_append{1} '.native_ds0.1.ts_smooth4.25.R.corr_of_fc.allgrads.regressed_whole.dconn.nii'];
%     cifti_write(create_cifti(fpet_grads_regressed_rh, ...
%         'dense', 'R', valid_indices(2),...
%         'dense', 'R', valid_indices(2), ns...
%         ), grads_rh_name);