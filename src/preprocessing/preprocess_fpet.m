% ---- [13 Jul 2025, @Penghui Du]: updated the codes

% set_up;

for sub_name_ = sub_name_list
    sub_name = sub_name_{1};

    temp_dir = fullfile(work_dir, '.fpet_temp');
    mkdir(temp_dir);
    cd(temp_dir);

    % Read data, copy to temp folder and unzip
    disp(['---- Currently Processing ' sub_name]);
    disp('    ---- Copying data to temp folder...');
    fpet_pvc_dir = fullfile(deriv_dir, 'fpet_pvc', sub_name, 'mgx.gm.nii.gz');
    system(['cp ' fpet_pvc_dir ' .']);
    system('7za x mgx.gm.nii.gz');
    system('rm -rf mgx.gm.nii.gz');

    % Reading The unzipped fPET Data
    disp('    ---- Reading data...');
    fpet = single(spm_read_vols(spm_vol('mgx.gm.nii')));
    fpet_size = size(fpet);
    sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);

    % Sparse Image, So Only Pick Those Non-Empty Voxels To Deal With
    brain_mask = find(sum(fpet, 4) ~= 0);
    [I1, I2, I3] = ind2sub([size(fpet,1), size(fpet,2), size(fpet,3)], brain_mask);
    fpet_masked = zeros(length(brain_mask), size(fpet, 4));
    for i = 1: length(brain_mask)
        fpet_masked(i, :) = fpet(I1(i), I2(i), I3(i), :);
    end
    clear fpet
    t_frame = 16; % Reconstructed to 16s per frame
    min_excl = 30; % Exclude first 30 minutes
    f_excl = ceil(min_excl * 60 / t_frame);

    % Generate fPET data with differet detrending methods
    disp('    ---- Detrending...');

    % 1. fPET => no detrending
    volume_name = 'PVC'; 
    rel_path = ['fPET/' volume_name]; 
    save_fpet(work_dir, fpet_masked, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 2. fPET => 2nd order detrending
    volume_name = 'PVC.dr2'; 
    rel_path = ['fPET/' volume_name]; 
    fpet_masked_detr2 = spm_detrend(fpet_masked', 2)';  
    save_fpet(work_dir, fpet_masked_detr2, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 3. fPET => 3rd order detrending
    volume_name = 'PVC.dr3'; 
    rel_path = ['fPET/' volume_name]; 
    fpet_masked_detr3 = spm_detrend(fpet_masked', 3)';   
    save_fpet(work_dir, fpet_masked_detr3, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 4. fPET => global signal detrending
    volume_name = 'PVC.drg'; 
    rel_path = ['fPET/' volume_name]; 
    fpet_masked_detrg = gsr2d(fpet_masked);
    save_fpet(work_dir, fpet_masked_detrg, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 5. fPET => exclude the beginning 30 min => 2nd order detrending
    volume_name = 'PVC.excl30.dr2'; 
    rel_path = ['fPET/' volume_name]; 
    fpet_masked_excl_detr2  = spm_detrend(fpet_masked(:, f_excl:end)', 2)'; 
    save_fpet(work_dir, fpet_masked_excl_detr2, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 6. fPET => exclude the beginning 30 min => 3rd order detrending
    volume_name = 'PVC.excl30.dr3'; 
    rel_path = ['fPET/' volume_name]; 
    fpet_masked_excl_detr3  = spm_detrend(fpet_masked(:, f_excl:end)', 3)';
    save_fpet(work_dir, fpet_masked_excl_detr3, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 7. fPET => exclude the beginning 30 min => global signal detrending
    volume_name = 'PVC.excl30.drg'; 
    rel_path = ['fPET/' volume_name]; 
    fpet_masked_excl_detrg = gsr2d(fpet_masked(:, f_excl:end));
    save_fpet(work_dir, fpet_masked_excl_detrg, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
    individual_vol_to_individual_surf;

    % 8. fPET => exclude the beginning 30 min => 3rd order detrending => random phase (seed set 1)
    for seed = 1: 10
        rng(seed);
        volume_name = ['PVC.excl30.dr3.rand_phase1.seed' num2str(seed)]; 
        rel_path = 'fPET/PVC.excl30.dr3.rand_phase1'; 
        fpet_masked_excl_detr3_rand1 = phase_randomization(fpet_masked_excl_detr3);
        save_fpet(work_dir, fpet_masked_excl_detr3_rand1, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
        individual_vol_to_individual_surf;
        if seed == 1
            fpet_rand1_all = cifti_read(fullfile(sub_dir, rel_path, [volume_name '.native_ds0.1.dtseries.nii'])).cdata;
        else
            fpet_rand1_all = [fpet_rand1_all, cifti_read(fullfile(sub_dir, rel_path, [volume_name '.native_ds0.1.dtseries.nii'])).cdata]; %#ok<AGROW>
        end
    end
    load_subj_surface;
    cifti_write( ...
        create_cifti(fpet_rand1_all(~midwall_mask, :), ...
            'dense', 'both', valid_indices, ...
            'series', [], [], ns ...
        ), fullfile(sub_dir, rel_path, 'PVC.excl30.dr3.rand_phase1.native_ds0.1.dtseries.nii') ...
    );
    system(['rm -rf ' fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path, '*seed*')])

    % 9. fPET => exclude the beginning 30 min => 3rd order detrending => random phase (seed set 2)
    for seed = 11:20
        rng(seed);
        volume_name = ['PVC.excl30.dr3.rand_phase2.seed' num2str(seed)]; 
        rel_path = 'fPET/PVC.excl30.dr3.rand_phase2'; 
        fpet_masked_excl_detr3_rand2 = phase_randomization(fpet_masked_excl_detr3);
        save_fpet(work_dir, fpet_masked_excl_detr3_rand2, fpet_size, I1, I2, I3, sub_name, rel_path, volume_name);
        individual_vol_to_individual_surf;
        if seed == 11
            fpet_rand2_all = cifti_read(fullfile(sub_dir, rel_path, [volume_name '.native_ds0.1.dtseries.nii'])).cdata;
        else
            fpet_rand2_all = [fpet_rand2_all, cifti_read(fullfile(sub_dir, rel_path, [volume_name '.native_ds0.1.dtseries.nii'])).cdata]; %#ok<AGROW>
        end
    end
    load_subj_surface;
    cifti_write( ...
        create_cifti(fpet_rand2_all(~midwall_mask, :), ...
            'dense', 'both', valid_indices, ...
            'series', [], [], ns ...
        ), fullfile(sub_dir, rel_path, 'PVC.excl30.dr3.rand_phase2.native_ds0.1.dtseries.nii') ...
    );
    system(['rm -rf ' fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path, '*seed*')]);

    system(['rm -rf ' fullfile(temp_dir, 'mgx.gm.nii* ')]);
    
end


%% Function for saving data
function save_fpet(work_dir, data_masked, data_size, I1, I2, I3, sub_name, rel_path, vol_name)
    disp(['    ---- Saving ' vol_name ' fPET data...']);
    sub_dir = fullfile(work_dir, 'derivatives', 'individual_mapping', sub_name);
    Hdr3d = spm_vol(fullfile(work_dir, sub_name, 'fPET', 'mc_pet_lr_std_mean.nii.gz'));
    data_save = zeros([data_size(1:3), size(data_masked, 2)]);
    for i = 1: length(I1)
        data_save(I1(i), I2(i), I3(i), :) = data_masked(i, :);
    end
    if ~exist(fullfile(sub_dir, rel_path), 'dir')
        mkdir(fullfile(sub_dir, rel_path));
        system(['cp ' fullfile(work_dir, sub_name, 'fPET', 'register_std.dat ' ) fullfile(work_dir, 'derivatives', 'individual_mapping', sub_name, rel_path)]);
    end
    nii4dw(data_save, Hdr3d, fullfile(sub_dir, rel_path, [vol_name '.nii.gz']));
end