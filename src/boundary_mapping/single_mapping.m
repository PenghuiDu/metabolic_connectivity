% ---- [02/01/2023 @Penghui Du] Created this code. 
% 
%    This function performs boundary mapping for individual functional data on individual surface.
%    [Important]: This function assumes that parpool is already started.
% 
%    - sub_name                       : name of given subject. (e.g., 'sub01')
%    - do_group_mapping (true/false)  : whether to perform group level or individual level mapping.
%    - rel_path                       : relative path to the functional data. (e.g., 'BOLD/run01', 'fPET')
%    - func_name                      : name of functional data on individual surface space (including midwall vertices). (e.g., 'prec_V4d_gs.native_ds0.1')
%    - on_fsLR (true/false)           : whether to analyze on fs_LR_32k or individual surface space
%    - ts_smooth                      : applied spatial smoothing on time series data before calculating FC. unit: mm
%    - filt_time                      : apply filtering on time series data before calculating FC. use low frequency part. unit: seconds
%    - fs                             : sampling frequency. 1/16 for PET data, 1/48 for PET ds3 data
%    - grads_only (true/false)        : don't do boundary mapping. only get the gradients.

%% 1. Setting up parameters
if do_group_mapping
    data_dir = fullfile(deriv_dir, 'group_mapping');
else
    data_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
end

if on_fsLR
    set_up;
    surfs_dir = conte_dir;
    surf_lh_dir = fullfile(surfs_dir, ['Conte69.' HEMS{1} '.midthickness.32k_fs_LR.surf.gii']);
    surf_rh_dir = fullfile(surfs_dir, ['Conte69.' HEMS{2} '.midthickness.32k_fs_LR.surf.gii']);
else
    surfs_dir = fullfile(deriv_dir, 'freesurfer', sub_name, 'surf');
    load_subj_surface;
    surf_lh_dir = fullfile(surfs_dir, [hems_h{1} '.midthickness_ds' d_fac '.surf.gii']);
    surf_rh_dir = fullfile(surfs_dir, [hems_h{2} '.midthickness_ds' d_fac '.surf.gii']);
end
cd(fullfile(data_dir, rel_path))

%% 2. Apply temporal filtering and spatial smoothing (if needed), load data and calculate FC

% Temporal Filtering
if ~exist('filt_time', 'var') || filt_time == -1
    filt_append = '';
else

    % Add filtering append
    if filt_time > 0
        filt_append = ['.lpf_1_' num2str(filt_time)]; % Low pass
    else
        filt_append = ['.hpf_1_' num2str(abs(filt_time))]; % High pass
    end
    
    % By default using fPET sampling rate = 1/16 Hz (16s per sliceFiltering )
    if ~exist('fs', 'var')
        fs = 1 / 16;  
    end

    % Cut off frequency of filtering
    fl = fs / (abs(filt_time) * fs); 
    
    % Create filter
    if filt_time > 0
        [b, a] = butter(6, fl/(fs/2), "low");
    else
        [b, a] = butter(6, fl/(fs/2), "high");
    end

    % Perform low / high pass filtering and save
    func_cifti = cifti_read([func_name '.dtseries.nii']);
    func_filtered = zeros(size(func_cifti.cdata));
    for vert_idx = 1: size(func_cifti.cdata, 1)
        func_filtered(vert_idx, :) = filtfilt(b, a, func_cifti.cdata(vert_idx, :));
    end
    cifti_write(create_cifti(func_filtered, ...
        'dense', 'both', {func_cifti.diminfo{1}.models{1}.vertlist, func_cifti.diminfo{1}.models{2}.vertlist}, ...
        'series', [], [], {func_cifti.diminfo{1}.models{1}.numvert, func_cifti.diminfo{1}.models{2}.numvert} ...
    ), [func_name filt_append '.dtseries.nii']);
end


% Spatial smoothing 
if ~exist('ts_smooth', 'var') || ts_smooth == -1
    % no smoothing
    func_data = cifti_read([func_name filt_append '.dtseries.nii']).cdata;
    if size(func_data, 1) == size(midwall_mask, 1)
        func_data = func_data(~midwall_mask, :);
    end
    ts_append = '';
else
    % apply extra smoothing before calculating FC
    ts_append = ['.ts_smooth' num2str(ts_smooth)];
    system(['wb_command -cifti-smoothing ' ...
            func_name filt_append '.dtseries.nii ' ...         % original functional time series
            num2str(ts_smooth) ' 0 COLUMN ' ...                                         % level of smoothing
            func_name filt_append ts_append '.dtseries.nii ' ...  % new smoothed time series
            '-left-surface ' surf_lh_dir ' -right-surface ' surf_rh_dir]);              % specify surfaces 
    func_data = cifti_read([func_name filt_append ts_append '.dtseries.nii']).cdata;
    if size(func_data, 1) == size(midwall_mask, 1)
        func_data = func_data(~midwall_mask, :);
    end
end
fc = calculate_fc(func_data, []);


% 3. Calculate corr_of_fc and local gradients
for hem_idx = 1: 2
    
    disp(['# Processing: ' func_name filt_append ts_append ', ' HEMS{hem_idx}]);
    disp('---- Calculating corr_of_fc');
    corr_of_fc = calculate_corroffc(fc(hem_indices_nomid{hem_idx}, :));
    corr_of_fc_cifti = create_cifti(corr_of_fc, ...
        'dense', HEMS{hem_idx}, valid_indices(hem_idx), ...
        'dense', HEMS{hem_idx}, valid_indices(hem_idx), ns ...
    );
    corr_of_fc_name = [func_name filt_append ts_append '.' HEMS{hem_idx} '.corr_of_fc'];
    cifti_write(corr_of_fc_cifti, [corr_of_fc_name '.dconn.nii']);
    
    % Calculate gradients for corr_of_fc
    disp('---- Calculating local gradients');
    grads_name = [corr_of_fc_name '.allgrads'];
    if on_fsLR
        surf_dir = fullfile(surfs_dir, ['Conte69.' HEMS{hem_idx} '.midthickness.32k_fs_LR.surf.gii']);
    else
        surf_dir = fullfile(surfs_dir, [hems_h{hem_idx} '.midthickness_ds' d_fac '.surf.gii']);
    end
    system(['wb_command -cifti-gradient ' corr_of_fc_name '.dconn.nii ROW ' grads_name '.dconn.nii -' hems_full{hem_idx} '-surface ' surf_dir]);
    
    % Remove intermediate corroffc file to save space
    system(['rm -rf ' corr_of_fc_name '.dconn.nii']);
end


% 4. Generate boundary maps
if ~exist('grads_only', 'var') || grads_only == false
    grads_prefix = [func_name filt_append ts_append];
    grads_postfix = 'corr_of_fc.allgrads';
    gradients_to_boundaries;
end