% [07/12/2025 @Penghui] Reformatted

set_up;

%% -------------1. Slice time correction ---------------  

% disp('Step 1: Performing slice time correction...')
% 
% sliceTimes = load('sliceTimes.mat');
% sliceTimes = sliceTimes.sliceTimes;
% 
% for sub_name_ = sub_name_list
%       
%     sub_name = sub_name_{1};
%     sub_read_dir = fullfile(work_dir, sub_name);
%     sub_save_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
% 
%     for run_idx = run_begin: run_end
% 
%         run_name = num2str(run_idx, 'run%02d');
%         run_read_dir = fullfile(sub_read_dir, 'BOLD', run_name);
%         run_save_dir = fullfile(sub_save_dir, 'BOLD', run_name);
%         cd(run_read_dir);
%         fprintf(['\n# currently running: ', sub_name, ', ', run_name, '.\n\n']);
% 
%         % Get Repetition Time (/ms) and number of frames
%         filename = dir('task-rest*nii.gz*');  % Find original Data
%         TRDir = fullfile(run_save_dir, 'TR');
%         nframesDir = fullfile(run_save_dir, 'nframes');
%         system(['mri_info ' filename(1).name ' --tr --o ', TRDir]);
%         system(['mri_info ' filename(1).name ' --nframes --o ', nframesDir]);
%         TR = load(TRDir) / 1000;  % Repetition time (/s)
%         Nfrs = load(nframesDir); % Number of frames
% 
%         % Rotate the original data to match the direction of standard template in FSL
%         system(['fslreorient2std ', filename(1).name, ' ', fullfile(run_save_dir, 'V4d_std')]);  
% 
%         % Do slice time correction on 'V4d_std.nii.gz' using AFNI.
%         % Reference time point is 500ms (midpoint). The new file has prefix 'stc_V4d'.
%         cd(run_save_dir)
%         sliceTimeFileDir = 'slicetime.txt';  
%         dlmwrite(sliceTimeFileDir, sliceTimes * 1000, 'delimiter', ' '); %#ok<DLMWT> % Record slice time in file (/ms)
%         system(['3dTshift -TR ', num2str(TR * 1000), ...
%                 ' -tzero ', num2str(TR * 500), ... 
%                 ' -prefix stc_V4d', ... 
%                 ' -tpattern @', sliceTimeFileDir, ...
%                 ' V4d_std.nii.gz']);
% 
%         % Use 3dTcat command in AFNI to get time points (4:end) in "stc_V4d+orig". 
%         % +orig means the data is in original brain space
%         Nskip = 4;  
%         system(['3dTcat -prefix sstc_V4d stc_V4d+orig', '[', num2str(Nskip), '..$]']);  
% 
%         % Choose middle time point as reference, use 3dvolreg in AFNI to
%         % perform motion correction, and save as mcsstc_V4d.nii.gz, and
%         % save detailed parameters to motpara, motpara.txt, motpara_rot.
%         % (Input is sstc_V4d+orig)
%         Nref = fix((Nfrs-Nskip)/2); 
%         system(['3dvolreg -prefix mcsstc_V4d.nii ', ... 
%                 ' -dfile motpara -1Dfile motpara.txt -1Dmatrix_save motpara_rot ', ...          
%                 ' -base ', num2str(Nref-1), ... 
%                 '  sstc_V4d+orig']);  
% 
%         % Calculate mean signal, write nii, and delete temp files
%         system('fslmaths mcsstc_V4d.nii -Tmean mcsstc_V4d_ave.nii && gunzip mcsstc_V4d_ave.nii.gz');
%         delete *orig* V4d_std.nii.gz     
%     end    
% end  

%% ------------- 2. Perform nuisance regression ---------------  

disp('Step 2: Performing nuisance regression')

for sub_name_ = sub_name_list

    sub_name = sub_name_{1};
    sub_read_dir = fullfile(work_dir, sub_name);
    sub_save_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);

    for run_idx = 1: 6

        run_name = num2str(run_idx, 'run%02d');
        run_read_dir = fullfile(sub_read_dir, 'BOLD', run_name);
        run_save_dir = fullfile(sub_save_dir, 'BOLD', run_name);
        fprintf(['\n# currently running: ', sub_name, ', ', run_name, '.\n\n'])
        cd(run_save_dir)

        mot = load(fullfile(run_read_dir, 'motpara.txt'));
        t = 1:size(mot,1);

        % detrend X by different orders 
        X = [t(:), t(:).^2, spm_detrend(mot, 2), spm_detrend(mot, 2).^2];      
        V4dhdr = spm_vol(fullfile(run_read_dir, 'mcsstc_V4d.nii'));  % Header
        V4d = spm_read_vols(V4dhdr); % Read all the volume (voxel).
        V2d = vol4d2d(V4d); % Turn 4d array into 2d (time x space)
        gs = mean(V2d, 2); % Take the temporal average of V2d 

        % basic preprocessing. [1, 1, 1, ... 1, X(1), X(2), ..., X(N)]
        V4d_reg = regress_vol_sim(V4d, append_ones(X));

        % with global signal regression  
        V4d_reg_gs = regress_vol_sim(V4d, append_ones([X gs]));  

        % Component Based Noise Correction Method 
        % Do erosion to make sure it's pure "white matter signal"
        % Use SVD to get the main component of WM / CSF signals, and assume
        %   they are the main contributer to the noise (to avoid
        %   introducing new source of noise)

        system(['cp ', run_read_dir, '/parc/aseg.nii.gz ', run_save_dir, '/parc/aseg.nii.gz && gunzip -f parc/aseg.nii.gz']);
        asegDir = fullfile(run_save_dir, 'parc/aseg.nii');
        aseghdr = spm_vol(asegDir);  
        aseg = spm_read_vols(aseghdr);  
        csfmask = find(aseg == 4 | aseg == 43);  
        wmmask = aseg == 2 | aseg == 41;  % could test with further erosion       
        wm = aseg*0; 
        wm(wmmask) = 1;
        system(['cp ', run_read_dir, '/parc/white.nii.gz ', run_save_dir, '/parc/white.nii.gz']);
        nii4dw(wm, aseghdr, 'parc/white.nii.gz');  
        system(['3dmask_tool -input parc/white.nii.gz', ...
                ' -prefix parc/white_ero.nii -dilate_input -1']);

        Scsf = spm_detrend(V2d(:, csfmask),2);  
        [u, s , ~] = svd(Scsf, 'econ'); 
        Scsfsvd = u(:,1:5)*s(1:5,1:5); 
%         mScsf = mean(Scsf, 2);  
%         dmScsf = diff(mScsf);  
%         dmScsf = [dmScsf; dmScsf(end)];  

        wmmask = spm_vol('parc/white_ero.nii');
        wmmask = spm_read_vols(wmmask); 
        Swm = spm_detrend(V2d(:, wmmask > 0),2);  
        [u, s, v] = svd(Swm, 'econ'); 
        Swmsvd = u(:,1:5)*s(1:5,1:5);   
%         mSwm = mean(Swm, 2);  
%         dmSwm = diff(mSwm);  
%         dmSwm = [dmSwm; dmSwm(end)];  

        V4d_reg_compcorr = regress_vol_sim(V4d, append_ones([X Scsfsvd Swmsvd]));  

        if exist(fullfile(run_read_dir, 'mcsstc_V4d_ave.nii'), 'file')
            V3dhdr = spm_vol(fullfile(run_read_dir, 'mcsstc_V4d_ave.nii'));
        elseif exist(fullfile(run_read_dir, 'mcsstc_V4d_ave.nii.gz'), 'file')
            V3dhdr = spm_vol(fullfile(run_read_dir, 'mcsstc_V4d_ave.nii.gz'));
        else
            error("mcsstc_V4d_ave not found!");
        end
        nii4dw(V4d_reg, V3dhdr, 'prec_V4d'); 
        nii4dw(V4d_reg_gs, V3dhdr, 'prec_V4d_gs'); 
        nii4dw(V4d_reg_compcorr, V3dhdr, 'prec_V4d_compcorr'); 
    end  
end  

%% -------------3. register indivisual's functional data to anatomy data (bbregister) ---------------  

% ---- Already Done ----

% for isub = 1
    
%     Maindir = ['/autofs/cluster/visuo/users/jingyuan/DATA/PET/monash_rsPET-fMRI/sub' AddZero(2, isub)];  

%     SUBJECTS_DIR = Maindir;  
%     SUBJECTS = SUBJECTS_DIR;  
%     SUBJECT_FS = '/recon'; % subject name  

%     setenv('SUBJECTS_DIR', SUBJECTS_DIR);  
%     setenv('SUBJECTS', SUBJECTS);  
%     setenv('SUBJECT_FS', SUBJECT_FS);   

%     for irun = 1:6
        
%         cd([Maindir '/run' AddZero(2, irun)])
%         refimg = 'mcsstc_V4d_ave.nii';  

%         system(['tkregister2 --s recon ', ...  
%                 '--fstarg --surf ', ...  
%                 '--mov ', refimg, ' ', ...  
%                 '--reg register_recon_tkr_std.dat --regheader'])  

%         % now do bbregister
%         system(['bbregister --init-reg register_recon_tkr_std.dat ', ... 
%                 '--mov ', refimg, ' ', ... 
%                 '--reg register_recon_bbr_std.dat --s recon --T2'])

%         % check the registration results 
%         system(['tkregister2 --surf ', ... 
%                 '--mov ', refimg, ' ', ... 
%                 '--reg register_recon_bbr_std.dat']);  
        
%         % save results to register_std.dat
%         system('cp register_recon_bbr_std.dat register_std.dat');  
        
    
%         % get brain segmentation 
%         mkdir parc  
%         system(['mri_label2vol ', ... 
%                 '--seg ' SUBJECTS_DIR '/recon/mri/aseg.mgz ', ... 
%                 '--temp ' refimg, ' ', ... 
%                 '--reg register_std.dat ', ... 
%                 '--fillthresh 0.2 ', ... 
%                 '--proj frac 0 1 .1 ', ... 
%                 '--subject recon --hemi rh ', ... 
%                 '--o parc/aseg.nii.gz']);          
        
%     end

% end  

%% ------------- 4. project individual data to individual T1 space, and convert to CIFTI format ---------------  

disp('Step 4: project individual data to individual T1 space, and convert to CIFTI format');
volume_names = {'prec_V4d', 'prec_V4d_gs', 'prec_V4d_compcorr'};

for sub_name_ = sub_name_list
    sub_name = sub_name_{1};
    disp(['---- Processing ' sub_name]);
    for run_idx = 1: 6
        for volume_name_ = volume_names
            volume_name = volume_name_{1};
            run_name = num2str(run_idx, 'run%02d');
            rel_path = ['BOLD/' run_name];
            individual_vol_to_individual_surf;
        end
    end
end

volume_names = {'prec_V4d', 'prec_V4d_gs', 'prec_V4d_compcorr'};
for sub_name_ = sub_name_list
    sub_name = sub_name_{1};
    disp(['---- Processing ' sub_name]);
    sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
    for volume_name_ = volume_names
        func_name = [volume_name_{1} '.native_ds0.1'];
        concat_bold(sub_name, sub_dir, fullfile(sub_dir, 'BOLD', 'all_ses'), func_name);
    end
end



%% ------------- 5. Create random phased version BOLD fmri data, and project to surface space ---------------  
try
    disp('Step 5: create random phased data, resample to individual T1 space, and convert to CIFTI format');
    % volume_names = {'prec_V4d', 'prec_V4d_gs', 'prec_V4d_compcorr'};
    volume_names = {'prec_V4d_compcorr'};
    for real_volume_name_ = volume_names
        for sub_name_ = sub_name_list
        
            sub_name = sub_name_{1};
            real_volume_name = real_volume_name_{1};
            disp(['---- Generating shuffled fmri for ' sub_name '...']);
        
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
                
                bold_hdr = spm_vol([real_volume_name '.nii.gz']);
                bold_data = spm_read_vols(bold_hdr);
                [X, Y, Z, T] = size(bold_data);
                for seed = 1: 10
                    disp(['    ---- Processing: Seed' num2str(seed)]);
                    rng(seed);
                    bold_rand_phase = phase_randomization(reshape(bold_data, [X*Y*Z, T]));
                    bold_rand_phase = reshape(bold_rand_phase, [X, Y, Z, size(bold_rand_phase, 2)]);
                    if seed == 1
                        bold_rand_phase_all = bold_rand_phase;
                    else
                        bold_rand_phase_all = cat(4, bold_rand_phase_all, bold_rand_phase);
                    end
                end
                volume_name = [real_volume_name '.rand_phase'];
                nii4dw(bold_rand_phase_all, V3d_hdr, [volume_name '.nii.gz']);
                rel_path = ['BOLD/' run_name];
                individual_vol_to_individual_surf;
                system(['rm -rf ' volume_name '.nii.gz'])
            end
        end
    end
    
    volume_names = {'prec_V4d.rand_phase', 'prec_V4d_gs.rand_phase', 'prec_V4d_compcorr.rand_phase'};
    for sub_name_ = sub_name_list
        sub_name = sub_name_{1};
        disp(['---- Processing ' sub_name]);
        sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
        for volume_name_ = volume_names
            func_name = [volume_name_{1} '.native_ds0.1'];
            concat_bold(sub_name, sub_dir, fullfile(sub_dir, 'BOLD', 'all_ses'), func_name);
        end
    end
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end