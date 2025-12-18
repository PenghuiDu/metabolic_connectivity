% ---- [15 Jul 2025, @Penghui Du]: Rewrote for clarity
% 
%   This function performs boundary mapping on both real and random phased
%   data for all subjects, and regress gradients of random phased data from 
%   real data before resampling to fs_LR_32k and generating the final boundary maps.
% 
%    - real_path: relative path to the functional data. (e.g., 'BOLD/all_ses', 'fPET/PVC.excl30.dr3', 'Synth')
%    - real_name: name of real functional data on individual surface space
%    - sham_path: relative path to the sham data. (e.g., 'BOLD/all_ses', 'fPET/PVC.excl30.dr3.rand_phase2')
%    - sham_name: name of random phased data on individual surface space 
%    - ts_smooth: applied spatial smoothing on time series data before calculating FC. unit: mm
%    - filt_time: apply filtering on time series data before calculating FC. use low frequency part. unit: seconds
%    - fs: sampling frequency. 1/16 for PET data, 1/48 for PET ds3 data
%    - do_regress (true/false): if false, then do group mapping without regression
%    - group_path: relative path to save group level results. =real_path by default

get_appends;

if exist('specified_sub_name_list', 'var')
    name_list = specified_sub_name_list;
else
    name_list = sub_name_list;
end

for sub_name_ = name_list
    
    sub_name = sub_name_{1};
    disp(['---- Currently processing: ' sub_name]);

    % 1. Calculate gradients of functional data
    cd(fullfile(deriv_dir, 'individual_mapping', sub_name, real_path));
    rel_path = real_path;
    real_prefix = [real_name filt_append ts_append];
    func_name = real_name;
    grads_only = true;
    on_fsLR = false;
    do_group_mapping = false;
    single_mapping;
    clear func_name grads_only on_fsLR rel_path;
    
    % 2. Calculate gradients of sham data    
    if do_regress
        cd(fullfile(deriv_dir, 'individual_mapping', sub_name, sham_path));
        rel_path = sham_path;
        sham_prefix = [sham_name filt_append ts_append];
        func_name = sham_name;
        grads_only = true;
        on_fsLR = false;
        do_group_mapping = false;
        single_mapping;
        clear func_name grads_only on_fsLR rel_path;
    end

    % 3. Regress out sham gradients
    cd(fullfile(deriv_dir, 'individual_mapping', sub_name));
    load_subj_surface;
    dconn_name_l = [real_prefix '.L.corr_of_fc.allgrads' regress_append];
    dconn_name_r = [real_prefix '.R.corr_of_fc.allgrads' regress_append];
    dconn_name = [real_prefix '.corr_of_fc.allgrads' regress_append];
    if do_regress
        for hem_idx = 1: 2
            generate_regressed_gradients(...
                [real_path '/' real_prefix '.' HEMS{hem_idx} '.corr_of_fc.allgrads.dconn.nii'], ...
                [sham_path '/' sham_prefix '.' HEMS{hem_idx} '.corr_of_fc.allgrads.dconn.nii'], ...
                [real_path '/' real_prefix '.' HEMS{hem_idx} '.corr_of_fc.allgrads' regress_append '.dconn.nii'], ...
                HEMS{hem_idx}, valid_indices(hem_idx), ns ...
            );
        end
    end

    % 4. Resample regressed gradients to fs_LR_32k
    %    Note: The dconn file for each subject on fs_LR_32k is large, so we directly calculate the group average here.
    rel_path = real_path;
    cd(fullfile(deriv_dir, 'individual_mapping', sub_name, real_path));
    dconn_merge;    
    individual_dconn_to_fsLR;
    dconn_regressed_resampled_dir = [dconn_name '.to_fs_LR_32k.dconn.nii'];
    cd(fullfile(deriv_dir, 'individual_mapping', sub_name, real_path));
    grads_regressed_resampled = cifti_read(dconn_regressed_resampled_dir).cdata(~midwall_mask, ~midwall_mask);
    if strcmp(sub_name, name_list{1})
        grads_regressed_resampled_groupmean_lh = grads_regressed_resampled(1: n_lh_nomid    , 1: n_lh_nomid    ) / n_subs;
        grads_regressed_resampled_groupmean_rh = grads_regressed_resampled(n_lh_nomid+1: end, n_lh_nomid+1: end) / n_subs;
    else
        grads_regressed_resampled_groupmean_lh = grads_regressed_resampled_groupmean_lh + grads_regressed_resampled(1: n_lh_nomid    , 1: n_lh_nomid    ) / n_subs;
        grads_regressed_resampled_groupmean_rh = grads_regressed_resampled_groupmean_rh + grads_regressed_resampled(n_lh_nomid+1: end, n_lh_nomid+1: end) / n_subs;
    end
    system(['rm -rf ' fullfile(deriv_dir, 'individual_mapping', sub_name, real_path, '*.dconn.nii')]);
    system(['rm -rf ' fullfile(deriv_dir, 'individual_mapping', sub_name, sham_path, '*.dconn.nii')]);
end

% 5. Save regressed, resampled then group averaged gradients
if ~exist('group_path', 'var')
    group_path = real_path;
end
group_data_dir = fullfile(deriv_dir, 'group_mapping', group_path);
groupmean_postfix = ['corr_of_fc.allgrads' regress_append '.to_fs_LR_32k.groupmean'];

if ~exist(group_data_dir, 'dir')
    mkdir(group_data_dir);
end
set_up;
cd(group_data_dir)

cifti_write(create_cifti(grads_regressed_resampled_groupmean_lh, ...
    'dense', 'L', valid_indices(1), ...
    'dense', 'L', valid_indices(1), ns ...
), [real_prefix '.L.' groupmean_postfix '.dconn.nii']);

cifti_write(create_cifti(grads_regressed_resampled_groupmean_rh, ...
    'dense', 'R', valid_indices(2), ...
    'dense', 'R', valid_indices(2), ns ...
), [real_prefix '.R.' groupmean_postfix '.dconn.nii']);

% 6. Perform group level boundary mapping
p = parpool(6);
rel_path = group_path;
do_group_mapping = true;
on_fsLR = true;
grads_prefix = real_prefix;
grads_postfix = groupmean_postfix;
gradients_to_boundaries;
delete(p);

function generate_regressed_gradients(real_dir, sham_dir, regressed_dir, HEM, valid_indices_hem, ns)
    real_grads = cifti_read(real_dir).cdata;
    sham_grads = cifti_read(sham_dir).cdata;
    coeff = sum(real_grads .* sham_grads, "all") ./ sum(sham_grads .* sham_grads, "all");
    regressed_grads = real_grads - sham_grads .* coeff;
    cifti_write(create_cifti(regressed_grads, ...
        'dense', HEM, valid_indices_hem,...
        'dense', HEM, valid_indices_hem, ns...
    ), regressed_dir);
end