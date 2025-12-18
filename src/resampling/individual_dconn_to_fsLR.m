% ---- [17 Jul 2024 @Penghui Du] Created this code
% ---- [14 Jul 2025 @Penghui Du] Refactored
% 
%    This function converts given #connectivity# data on individual surface space to fsLR_32k common space (in GIFTI format).
%
%    - sub_name: name of given subject. (e.g., 'sub01')
%    - rel_path: relative path to the functional data. (e.g., 'BOLD/run01', 'fPET')
%    - dconn_name: name of dconn data to be resampled. 
%    - specify_out: specify where to save the output data. "" for default
set_up;
sub_dir = fullfile(deriv_dir, 'individual_mapping', sub_name);
cd(sub_dir);

if exist(fullfile(sub_dir, rel_path, [dconn_name '.dconn.nii']), 'file')
    dconn_dir = fullfile(sub_dir, rel_path, [dconn_name '.dconn.nii']);
else
    disp(fullfile(sub_dir, rel_path, [dconn_name '.dconn.nii']))
    error("FC Not Found!");
end

if ~exist("specify_out", "var") || specify_out == ""
    output_dir_ = fullfile(sub_dir, rel_path, [dconn_name '.to_fs_LR_32k.dconn.nii']);
else
    output_dir_ = specify_out;
end

cd(fullfile(deriv_dir, 'freesurfer', sub_name));

system(['wb_command -cifti-resample-dconn-memory ' dconn_dir ' $CONTE/template.dtseries.nii COLUMN ' ...
        'ADAP_BARY_AREA CUBIC ' output_dir_ ' ' ...
        '-left-spheres surf/lh.sphere.reg_ds' d_fac '.surf.gii $RS/fs_LR-deformed_to-fsaverage.L.sphere.32k_fs_LR.surf.gii ' ...
        '-left-area-surfs surf/lh.midthickness_ds' d_fac '.surf.gii surf/' sub_name '.L.midthickness.32k_fs_LR.surf.gii ' ...
        '-right-spheres surf/rh.sphere.reg_ds' d_fac '.surf.gii $RS/fs_LR-deformed_to-fsaverage.R.sphere.32k_fs_LR.surf.gii ' ...
        '-right-area-surfs surf/rh.midthickness_ds' d_fac '.surf.gii surf/' sub_name '.R.midthickness.32k_fs_LR.surf.gii ']);
