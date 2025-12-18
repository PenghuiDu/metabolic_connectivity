% [07/12/2025 @Penghui Du]: Updated code structure

%% Generate all test files for run01 and select optimal threshold for brain extraction
% sub_name = 'sub01';
% run_name = 'run01';
% for thresh = linspace(0.1, 0.6, 6)
% 
%     system(['bet2 ' ...
%         fullfile(work_dir, sub_name, 'BOLD', run_name, 'mcsstc_V4d_ave.nii.gz ') ...
%         fullfile(work_dir, sub_name, 'BOLD', run_name, ['mcsstc_V4d_ave_bet' num2str(thresh) '.nii.gz -f ' num2str(thresh)]) ...
%     ]);
%     system(['freeview -v ' fullfile(work_dir, sub_name, 'BOLD', run_name, 'mcsstc_V4d_ave*')]);
%     system(['rm -rf mcsstc_V4d_ave_bet' num2str(thresh) '.nii.gz']);
% end

%% Quality Check
% thresh = thresh_list(sub_idx);
% for run_idx = 2: 6
%     run_name = num2str(run_idx, 'run%02d');
%     system(['bet2 ' ...
%         fullfile(work_dir, sub_name, 'BOLD', run_name, 'mcsstc_V4d_ave.nii.gz ') ...
%         fullfile(work_dir, sub_name, 'BOLD', run_name, ['mcsstc_V4d_ave_bet' num2str(thresh) '.nii.gz -f ' num2str(thresh)])]);
%     system(['freeview -v ' fullfile(work_dir, sub_name, 'BOLD', run_name, 'mcsstc_V4d_ave*')]);
%     system(['rm -rf mcsstc_V4d_ave_bet' num2str(thresh) '.nii.gz']);
% end


%% Recorded thresholds and related paths
thresh_list = [...
    0.3, 0.4, 0.5, 0.4, 0.5, 0.4, 0.5, 0.4, 0.5, 0.4, ...
    0.4, 0.5, 0.4, 0.4, 0.4, 0.5, 0.5, 0.4, 0.4, 0.4, ...
    0.4, 0.4, 0.3, nan, 0.3, 0.4, 0.4 ...
];

%% [Static ALFF]: Extract brain and calculate ALFF

file_name = 'prec_bet_bpass_pscstd';

for sub_name_ = sub_name_list

    sub_name = sub_name_{1};

    for run_idx = 1: 6
    
        % --------------------- Calculate ALFF ---------------------
        run_name = num2str(run_idx, 'run%02d');
        run_dir = fullfile(work_dir, sub_name, 'BOLD', run_name);
        run_deriv_dir = fullfile(deriv_dir, 'individual_mapping', sub_name, 'BOLD', run_name);
        cd(run_deriv_dir);

        fprintf(['\n# Brain Extraction and ALFF Calculation: ', sub_name, ', ', run_name, '.\n\n'])

        system(['bet2 ' ...
            fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz ') ...
            'mcsstc_V4d_ave_bet '...
            '-f ' num2str(thresh_list(sub_idx)) ' -m']);
        

        V4d_reg_hdr = spm_vol(fullfile(run_dir, 'prec_V4d.nii.gz'));
        V4d_reg = spm_read_vols(V4d_reg_hdr);
        V4d_reg_bet = zeros(size(V4d_reg));
        bet_mask_hdr = spm_vol('mcsstc_V4d_ave_bet_mask.nii.gz');
        bet_mask = spm_read_vols(bet_mask_hdr);
        for t = 1: size(V4d_reg, 4)
            V4d_reg_bet(:, :, :, t) = V4d_reg(:, :, :, t) .* bet_mask;
        end

        if exist(fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz'), 'file')
            V3d_hdr = spm_vol(fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz'));
        elseif exist(fullfile(run_dir, 'mcsstc_V4d_ave.nii'), 'file')
            V3d_hdr = spm_vol(fullfile(run_dir, 'mcsstc_V4d_ave.nii'));
        else
            error('No such file: mcsstc_V4d_ave');
        end

        nii4dw(V4d_reg_bet, V3d_hdr, 'prec_V4d_bet.nii.gz');
        system('3dBandpass -dt 2.45 -prefix prec_V4d_bet_bpass.nii.gz 0.01 0.1 prec_V4d_bet.nii.gz');
        system(['fslmaths prec_V4d_bet_bpass.nii.gz -Tstd -div mcsstc_V4d_ave_bet.nii.gz -mul 100 ' file_name]);
        system('rm -rf prec_V4d_bet_bpass.nii.gz mcsstc_V4d_ave_bet*');
        
        % --------------------- Convert ALFF to surface space ---------------------
        fprintf(['\n# Resample to surface space: ', sub_name, ', ', run_name, '.\n\n']);
        for ihemi = 1:length(hems_h)

            system(['mri_vol2surf --mov ' file_name '.nii.gz ', ...  % The original file to be projected
                                '--reg register_std.dat ', ... ` % Parameters to project functional data to anatomy
                                '--hemi ' hems_h{ihemi} ' --projfrac 0.5 ', ...  % Hemisphere
                                '--srcsubject ' sub_name ' ', ...
                                '--trgsubject fsaverage ', ...  % Target subject.
                                '--o ' hems_h{ihemi} '.' file_name '.164k_fsavg.nii.gz ', ...  % Output file name
                                '--reshape --interp trilinear']);

            system(['wb_command -metric-convert -from-nifti ' hems_h{ihemi} '.' file_name '.164k_fsavg.nii.gz ' ... 
                    '$RS/fsaverage_std_sphere.' HEMS{ihemi} '.164k_fsavg_' HEMS{ihemi} '.surf.gii '...
                    hems_h{ihemi} '.' file_name '.164k_fsavg.func.gii']);

            system(['wb_command -metric-resample ' hems_h{ihemi} '.' file_name '.164k_fsavg.func.gii', ...
                                ' $RS/fsaverage_std_sphere.' HEMS{ihemi} '.164k_fsavg_' HEMS{ihemi} '.surf.gii', ...
                                ' $RS/fs_LR-deformed_to-fsaverage.' HEMS{ihemi} '.sphere.32k_fs_LR.surf.gii' ...
                                ' ADAP_BARY_AREA ' file_name '.' hems_h{ihemi} '.32k_fs_LR.func.gii', ... 
                                ' -area-metrics $RS/fsaverage.' HEMS{ihemi} '.midthickness_va_avg.164k_fsavg_' HEMS{ihemi} '.shape.gii', ... 
                                ' $RS/fs_LR.' HEMS{ihemi} '.midthickness_va_avg.32k_fs_LR.shape.gii']);
        end
        system(['wb_command -cifti-create-dense-timeseries '...
                file_name '.32k_fs_LR.dtseries.nii ' ...
                '-left-metric ' file_name '.lh.32k_fs_LR.func.gii '...
                '-right-metric ' file_name '.rh.32k_fs_LR.func.gii'])
        system('rm -rf *lh.* *rh.*');
        
    end
end  


%% [Dynamic ALFF]: Extract brain and calculate ALFF

file_name = 'prec_bet_bpass_pscstd_ts';
for sub_name_ = sub_name_list
     
    sub_name = sub_name_{1}; 

    for run_idx = 1: 6
    
        % --------------------- Calculate ALFF ---------------------
        run_name = num2str(run_idx, 'run%02d');
        run_dir = fullfile(work_dir, sub_name, 'BOLD', run_name);
        run_deriv_dir = fullfile(deriv_dir, 'individual_mapping', sub_name, 'BOLD', run_name);
        cd(run_deriv_dir);

        fprintf(['\n# Brain Extraction and dALFF Calculation: ', sub_name, ', ', run_name, '.\n\n'])

        system(['bet2 ' ...
            fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz ') ...
            'mcsstc_V4d_ave_bet '...
            '-f ' num2str(thresh_list(sub_idx)) ' -m']);


        if exist(fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz'), 'file')
            V3d_hdr = spm_vol(fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz'));
        elseif exist(fullfile(run_dir, 'mcsstc_V4d_ave.nii'), 'file')
            V3d_hdr = spm_vol(fullfile(run_dir, 'mcsstc_V4d_ave.nii'));
        else
            error('No such file: mcsstc_V4d_ave');
        end

        prec_V4d_bet_hdr = spm_vol('prec_V4d_bet.nii.gz');
        prec_V4d_bet = spm_read_vols(prec_V4d_bet_hdr);

        % Each run has 239 (= 2 * 7 * 17) TRs (10min), TR = 2.45s
        % Calculate ALFF for each 26 TR (63.7s) time interval 
        % Slide the time interval by 1 TR (2.45s) each step

        ALFF_ts = zeros([V3d_hdr.dim, 213]);
        cnt = 0;
        for int_r = 26: 239
            int_l = int_r - 25;
            cnt = cnt + 1;
            nii4dw(prec_V4d_bet(:, :, :, int_l: int_r), V3d_hdr, sprintf('prec_V4d_bet_tmp%02d.nii.gz', cnt));
            system(sprintf('3dBandpass -dt 2.45 -prefix prec_V4d_bet_bpass_tmp%02d.nii.gz 0.01 0.1 prec_V4d_bet_tmp%02d.nii.gz', [cnt, cnt]));
            system(sprintf('fslmaths prec_V4d_bet_bpass_tmp%02d.nii.gz -Tstd -div mcsstc_V4d_ave_bet.nii.gz -mul 100 prec_bet_bpass_pscstd_tmp%02d', [cnt, cnt]));
            ALFF_ts(:, :, :, cnt) = spm_read_vols(spm_vol(sprintf('prec_bet_bpass_pscstd_tmp%02d.nii.gz', cnt)));        
            system('rm -rf *_tmp*');
        end
        system('rm -rf mcsstc_V4d_ave_bet*');
        nii4dw(ALFF_ts, V3d_hdr, [file_name '.nii.gz']);

        % --------------------- Convert ALFF to individual surface space ---------------------
        rel_path = ['BOLD/' run_name];
        volume_name = 'prec_bet_bpass_pscstd_ts';
        individual_vol_to_individual_surf;
    end
end  


for sub_name_ = sub_name_list
    sub_name = sub_name_{1};
    disp(['---- Processing ' sub_name]);
    sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
    func_name = 'prec_bet_bpass_pscstd_ts.native_ds0.1';
    concat_bold(sub_name, sub_dir, fullfile(sub_dir, 'BOLD', 'all_ses'), func_name);
end


%% Generate random shuffled surrogate of dALFF, and concatenate

for sub_name_ = sub_name_list

    sub_name = sub_name_{1};
    disp(['---- Generating shuffled dALFF for ' sub_name '...']);

    for run_idx = 1: 6

        run_name = num2str(run_idx, 'run%02d');
        run_dir = fullfile(work_dir, sub_name, 'BOLD', run_name);
        run_deriv_dir = fullfile(deriv_dir, 'individual_mapping', sub_name, 'BOLD', run_name);
        cd(run_deriv_dir);
        
        if exist(fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz'), 'file')
            V3d_hdr = spm_vol(fullfile(run_dir, 'mcsstc_V4d_ave.nii.gz'));
        elseif exist(fullfile(run_dir, 'mcsstc_V4d_ave.nii'), 'file')
            V3d_hdr = spm_vol(fullfile(run_dir, 'mcsstc_V4d_ave.nii'));
        else
            error('No such file: mcsstc_V4d_ave');
        end
        real_volume_name = 'prec_bet_bpass_pscstd_ts';
        alff_hdr = spm_vol([real_volume_name '.nii.gz']);
        alff_data = spm_read_vols(alff_hdr);
        [X, Y, Z, T] = size(alff_data);

        for seed = 1: 10
            rng(seed);
            disp(['    ---- Processing: Seed' num2str(seed)]);
            alff_rand_phase = phase_randomization(reshape(alff_data, [X*Y*Z, T]));
            alff_rand_phase = reshape(alff_rand_phase, [X, Y, Z, size(alff_rand_phase, 2)]);
            if seed == 1
                alff_rand_phase_all = alff_rand_phase;
            else
                alff_rand_phase_all = cat(4, alff_rand_phase_all, alff_rand_phase);
            end

        end
        volume_name = [real_volume_name '.rand_phase.seed' num2str(seed)];
        nii4dw(alff_rand_phase, V3d_hdr, [volume_name '.nii.gz']);
        rel_path = ['BOLD/' run_name];
        individual_vol_to_individual_surf;

    end
end


for sub_name_ = sub_name_list
    sub_name = sub_name_{1};
    disp(['---- Processing ' sub_name]);
    sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
    func_name = 'prec_bet_bpass_pscstd_ts.rand_phase.native_ds0.1';
    concat_bold(sub_name, sub_dir, fullfile(sub_dir, 'BOLD', 'all_ses'), func_name);
end
