% ---- [12 Dec 2023, @Penghui Du]: created this code
% ---- [25 Jul 2024, @Penghui Du]: updated resampling approach
% ---- [13 Jul 2025, @Penghui Du]: reformatting
%
%    This function converts given individual volume data to individual 
%    surface space, and store it in CIFTI format.
%
%    - sub_name: name of given subject. (e.g., 'sub01')
%    - rel_path: relative path to the functional data. (e.g., 'BOLD/run01', 'fPET')
%    - volume_name: name of volume data to be converted. (e.g., 'prec_V4d')

%% Setting up paths
set_up;

% Make sure register.dat exists
cd(fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path));
if ~exist('register_std.dat', 'file')
    if exist('../register_std.dat', 'file')
        system('cp ../register_std.dat ./register_std.dat');
    elseif exist(fullfile(work_dir, sub_name, rel_path, 'register_std.dat'), 'file')
        system(['cp ' fullfile(work_dir, sub_name, rel_path, 'register_std.dat') ' ./register_std.dat']);
    else
        error('Register Data Not Found!');
    end
end

% Make sure volume data exists
if exist([volume_name '.nii.gz'], 'file')
    volume_path = fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path, [volume_name '.nii.gz']);
elseif exist(fullfile(work_dir, sub_name, rel_path, [volume_name '.nii.gz']), 'file')
    volume_path = fullfile(work_dir, sub_name, rel_path, [volume_name '.nii.gz']);
else
    disp(fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path, [volume_name '.nii.gz']))
    error("Volume File Not Found!");
end

%% Surface metric preprocessing
cd(fullfile(deriv_dir, 'freesurfer', sub_name, 'surf'));
if ~exist(['rh.midthickness_ds' d_fac '.very_inflated.surf.gii'], 'file')
    for ihemi = 1: length(hems_h)
        hem = hems_h{ihemi};
        HEM = HEMS{ihemi};
        
        % Convert pial, white and sphere surfaces to GIFTI format
        system(['mris_convert ' hem '.pial ' hem '.pial.surf.gii']);
        system(['mris_convert ' hem '.white ' hem '.white.surf.gii']);
        system(['mris_convert ' hem '.sphere.reg ' hem '.sphere.reg.surf.gii']);
    
        % Downsample sphere.reg to ~14k vertices, and convert to GIFTI format
        system(['mris_decimate -d ' d_fac ' ' ...
                hem '.sphere.reg ' ...
                hem '.sphere.reg_ds' d_fac]);
        system(['mris_convert ' ...
                hem '.sphere.reg_ds' d_fac ' ' ...
                hem '.sphere.reg_ds' d_fac '.surf.gii']);
        
        % Downsample pial and white surfaces according to the downsampled sphere
        system(['wb_command -surface-resample ' ...
                hem '.pial.surf.gii ' ... % Pial surface to resample
                hem '.sphere.reg.surf.gii ' ... % Original sphere
                hem '.sphere.reg_ds' d_fac '.surf.gii ' ... % Downsampled sphere 
                'BARYCENTRIC ' hem '.pial_ds' d_fac '.surf.gii']); % New pial surface
        
        system(['wb_command -surface-resample ' ...
                hem '.white.surf.gii ' ... % White surface to resample
                hem '.sphere.reg.surf.gii ' ... % Original sphere
                hem '.sphere.reg_ds' d_fac '.surf.gii ' ... % Downsampled sphere hem '.midthickness_ds' d_fac '.surf.gii '
                'BARYCENTRIC ' hem '.white_ds' d_fac '.surf.gii']); % New pial surface
        
        % Generate downsampled midthickness surface
        system(['wb_command -surface-average ' ...
                hem '.midthickness_ds' d_fac '.surf.gii ' ... % Midthickness surface generated
                '-surf ' hem '.white_ds' d_fac '.surf.gii ' ... % Surface input 1
                '-surf ' hem '.pial_ds' d_fac '.surf.gii']); % Surface input 2
        system(['mris_convert ' hem '.midthickness_ds' d_fac '.surf.gii ' hem '.midthickness_ds' d_fac]);
        
        % Generate downsampled original ?h.orig in GIFTI format
        system(['mris_decimate -d ' d_fac ' ' hem '.orig ' hem '.orig_ds' d_fac]);
        system(['mris_convert ' hem '.orig_ds' d_fac ' ' hem '.orig_ds' d_fac '.surf.gii']);
    
        % Generate inflated & super_inflated midthickness surface (for visualization)
        system(['wb_command -surface-inflation ' ...
                hem '.orig_ds' d_fac '.surf.gii ' ...
                hem '.midthickness_ds' d_fac '.surf.gii 3 0.7 13 1.02 '...
                hem '.midthickness_ds' d_fac '.inflated.surf.gii']);
        system(['wb_command -surface-inflation ' ...
                hem '.orig_ds' d_fac '.surf.gii ' ...
                hem '.midthickness_ds' d_fac '.surf.gii 10 0.9 20 1.02 '...
                hem '.midthickness_ds' d_fac '.very_inflated.surf.gii']);
    
        % Align individual midthickness_ds surface with fs_LR_32k
        system(['wb_command -surface-resample ' ...
                hem '.midthickness_ds' d_fac '.surf.gii ' ... % Individual midthick_ds
                hem '.sphere.reg_ds' d_fac '.surf.gii ' ... % Individual sphere_ds
                '$RS/fs_LR-deformed_to-fsaverage.' HEMS{ihemi} '.sphere.32k_fs_LR.surf.gii ' ... % Match to fs_LR_32k midthick
                'BARYCENTRIC ' sub_name '.' HEMS{ihemi} '.midthickness.32k_fs_LR.surf.gii']); % New midthick surf, aligned with fs_LR_32k (with 32k vertices)

        % Resample midwall mask from fs_LR_32k to individual surface
        system(['wb_command -metric-resample '...
                '$GORDON/medial_wall.' HEM '.32k_fs_LR.func.gii ' ... % Midwall in fs_LR_32k surface space
                '$RS/fs_LR-deformed_to-fsaverage.' HEM '.sphere.32k_fs_LR.surf.gii ' ... % Sphere of fs_LR_32k 
                hem '.sphere.reg_ds' d_fac '.surf.gii ' ... % Individual sphere_ds
                'ADAP_BARY_AREA ' hem '.medial_wall.func.gii ' ... % Path of output midwall in individual surface space
                '-area-surfs ' sub_name '.' HEM '.midthickness.32k_fs_LR.surf.gii ' hem '.midthickness_ds' d_fac '.surf.gii']); % Surface metrics
    end
    system(['wb_command -cifti-create-dense-timeseries '...
            'medial_wall.dtseries.nii '...
            '-left-metric lh.medial_wall.func.gii '...
            '-right-metric rh.medial_wall.func.gii ']);
end

%% Start resampling

cd(fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path));
for ihemi = 1: length(hems_h)
    hem = hems_h{ihemi};

    % Convert volume space data to individual surface space (downsampled)
    system(['mri_vol2surf' ...
            ' --srcsubject ' sub_name ...
            ' --mov ' volume_path ...                                     % Path of input volume space data
            ' --reg register_std.dat', ...                                % Register info
            ' --hemi ' hem ...                                            % Which hemisphere
            ' --surf midthickness_ds' d_fac ...                           % Which surface to match
            ' --o ' hem '.' volume_name '.native_ds' d_fac '.nii.gz', ... % Path of output surface space data
            ' --reshape' ...                                              % To make sure dimensions fit
            ' --interp trilinear']);                                      % Using trilinear interpolation 
    
    % Convert individual surface space data from NIFTI to GIFTI format
    system(['wb_command -metric-convert -from-nifti ' ...
            hem '.' volume_name '.native_ds' d_fac '.nii.gz ' ... % Input NIFTI file 
            fullfile(deriv_dir, 'freesurfer', sub_name, 'surf', [hem '.sphere.reg_ds' d_fac '.surf.gii ']) ... % Corresponding surface 
            hem '.' volume_name '.native_ds' d_fac '.func.gii']); % Output GIfTI file
end

% Merge left and right hemispheres
system(['wb_command -cifti-create-dense-timeseries '...
        volume_name '.native_ds' d_fac '.dtseries.nii ' ... % New dense time series
        '-left-metric lh.' volume_name '.native_ds' d_fac '.func.gii '... % Left hemi
        '-right-metric rh.' volume_name '.native_ds' d_fac '.func.gii']); % Right hemi
system('rm -rf lh* rh*');