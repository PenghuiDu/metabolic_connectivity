% ---- [13 Nov 2024, @Penghui Du]: created this code
% ---- [14 Jul 2025, @Penghui Du]: reformatted
%
%    This function converts given individual volume data to fs_LR_32k 
%    surface space, and store it in CIFTI format.
%
%    - sub_name: name of given subject. (e.g., 'sub01')
%    - rel_path: relative path to the functional data. (e.g., 'BOLD/run01', 'fPET')
%    - volume_name: name of volume data to be converted. (e.g., 'prec_V4d')

%% Setting up paths
set_up;
sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
cd(fullfile(sub_dir, rel_path));

% Make sure volume data exists
if exist([volume_name '.nii.gz'], 'file')
    volume_path = fullfile(sub_dir, rel_path, [volume_name '.nii.gz']);
else
    error("Volume File Not Found!");
end

%% Start resampling

for ihemi = 1: length(hems_h)
    hem = hems_h{ihemi};

    % 1. Resample individual volume data => fsaverage
    system(['mri_vol2surf' ...
            ' --mov ' volume_path ...                             % Path of input volume
            ' --reg register_std.dat' ...                         % Registeration info
            ' --hemi ' hem ...                                    % Which hemisphere to use
            ' --projfrac 0.5' ...                                 % Use midthickness
            ' --srcsubject ' sub_name ...
            ' --trgsubject fsaverage' ...                         % Resample to fsaverage first
            ' --o ' hem '.' volume_name '.164k_fsavg.nii.gz' ...  % Output name
            ' --reshape --interp trilinear']);                    % Trilinear Interpolation

    % 2. NIFTI to CIFTI conversion
    system(['wb_command -metric-convert -from-nifti ' ...
            hem '.' volume_name '.164k_fsavg.nii.gz ' ... 
            '$RS/fsaverage_std_sphere.' HEMS{ihemi} '.164k_fsavg_' HEMS{ihemi} '.surf.gii '...
            hem '.' volume_name '.164k_fsavg.func.gii']);

    % 3. fsaverage to fs_LR_32k resampling
    system(['wb_command -metric-resample ' hem '.' volume_name '.164k_fsavg.func.gii', ...
            ' $RS/fsaverage_std_sphere.' HEMS{ihemi} '.164k_fsavg_' HEMS{ihemi} '.surf.gii', ...
            ' $RS/fs_LR-deformed_to-fsaverage.' HEMS{ihemi} '.sphere.32k_fs_LR.surf.gii' ...
            ' ADAP_BARY_AREA ' hem '.' volume_name '.32k_fs_LR.func.gii', ... 
            ' -area-metrics $RS/fsaverage.' HEMS{ihemi} '.midthickness_va_avg.164k_fsavg_' HEMS{ihemi} '.shape.gii', ... 
            ' $RS/fs_LR.' HEMS{ihemi} '.midthickness_va_avg.32k_fs_LR.shape.gii']);
end

% Merge left and right hemispheres
system(['wb_command -cifti-create-dense-timeseries'...
        ' ' volume_name '.32k_fs_LR.dtseries.nii' ...
        ' -left-metric lh.' volume_name '.32k_fs_LR.func.gii'...
        ' -right-metric rh.' volume_name '.32k_fs_LR.func.gii']);
system('rm -rf lh* rh*');