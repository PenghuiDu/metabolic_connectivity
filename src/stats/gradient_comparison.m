%% Compare fPET Gradients with Other Metabolite Informations

set_up;
cd(fullfile(deriv_dir, 'group_mapping', 'fPET', 'Gradient Comparison'))

%% 0. Load fPET Gradients in Glasser and Schaefer Parcellation 
fpet_glasser = cifti_read('PVC.excl30.dr3.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata;
fpet_schaefer = cifti_read('PVC.excl30.dr3.Schaefer_400ROIs.parcel.dw_gradients.dtseries.nii').cdata;

fpet_glasser_pc1_fslr = fpet_glasser(:, 1);
fpet_glasser_pc2_fslr = fpet_glasser(:, 2);
fpet_glasser_pc1_atlas = fslr_to_atlas(fpet_glasser_pc1_fslr, glasser_atlas_nomid);
fpet_glasser_pc2_atlas = fslr_to_atlas(fpet_glasser_pc2_fslr, glasser_atlas_nomid);

fpet_schaefer_pc1_fslr = fpet_schaefer(:, 1);
fpet_schaefer_pc2_fslr = fpet_schaefer(:, 2);
fpet_schaefer_pc1_atlas = fslr_to_atlas(fpet_schaefer_pc1_fslr, schaefer_400_atlas_nomid);
fpet_schaefer_pc2_atlas = fslr_to_atlas(fpet_schaefer_pc2_fslr, schaefer_400_atlas_nomid);

%% 1. Load Microstructural Covariance Gradient 1 and 2
strcov_gradient = table2array(readtable("strcov_gradient.csv"));
strcov_gradient_pc1_atlas = strcov_gradient(:, 1);
strcov_gradient_pc2_atlas = strcov_gradient(:, 2);
strcov_gradient_pc1_fslr = atlas_to_fslr(strcov_gradient_pc1_atlas, schaefer_400_atlas_nomid);
strcov_gradient_pc2_fslr = atlas_to_fslr(strcov_gradient_pc2_atlas, schaefer_400_atlas_nomid);

[r, p] = corr(strcov_gradient_pc1_atlas, fpet_schaefer_pc1_atlas);
fprintf("---- strcov PC1 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(strcov_gradient_pc1_atlas, fpet_schaefer_pc2_atlas);
fprintf("---- strcov PC1 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(strcov_gradient_pc2_atlas, fpet_schaefer_pc1_atlas);
fprintf("---- strcov PC2 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(strcov_gradient_pc2_atlas, fpet_schaefer_pc2_atlas);
fprintf("---- strcov PC2 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

cifti_write(create_cifti([strcov_gradient_pc1_fslr, strcov_gradient_pc2_fslr], ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'strcov_gradient.dtseries.nii');

%% 2. Load Geometry Eigenmodes
geometry_gradient_fslr = cifti_read('Geometrical_Eigenmodes.dtseries.nii').cdata;

geometry_gradient_pc2_fslr = geometry_gradient_fslr(:, 2);
geometry_gradient_pc3_fslr = geometry_gradient_fslr(:, 3);

% Deal with Assymetrical Values
geometry_gradient_pc2_fslr(1:n_lh_nomid) = geometry_gradient_pc2_fslr(1:n_lh_nomid) * -1;
geometry_gradient_pc3_fslr(1:n_lh_nomid) = geometry_gradient_pc3_fslr(1:n_lh_nomid) * -1;

geometry_gradient_pc2_roi_mean_atlas = fslr_to_atlas_mean(geometry_gradient_pc2_fslr, schaefer_400_atlas_nomid);
geometry_gradient_pc3_roi_mean_atlas = fslr_to_atlas_mean(geometry_gradient_pc3_fslr, schaefer_400_atlas_nomid);
geometry_gradient_pc2_roi_mean_fslr = atlas_to_fslr(geometry_gradient_pc2_roi_mean_atlas, schaefer_400_atlas_nomid);
geometry_gradient_pc3_roi_mean_fslr = atlas_to_fslr(geometry_gradient_pc3_roi_mean_atlas, schaefer_400_atlas_nomid);

clc;
[r, p] = corr(geometry_gradient_pc2_roi_mean_atlas, fpet_schaefer_pc1_atlas);
fprintf("---- Geometry PC2 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(geometry_gradient_pc2_roi_mean_atlas, fpet_schaefer_pc2_atlas);
fprintf("---- Geometry PC2 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(geometry_gradient_pc3_roi_mean_atlas, fpet_schaefer_pc1_atlas);
fprintf("---- Geometry PC3 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(geometry_gradient_pc3_roi_mean_atlas, fpet_schaefer_pc2_atlas);
fprintf("---- Geometry PC3 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

cifti_write(create_cifti([geometry_gradient_pc2_roi_mean_fslr, geometry_gradient_pc3_roi_mean_fslr], ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'Geometrical_Eigenmodes_2_and_3_ROI_Mean.dtseries.nii');

%% 3. Comparison to fMRI FC
fmri_fc_gradient = cifti_read('prec_V4d_compcorr.Schaefer_400ROIs.parcel.dw_gradients.dtseries.nii').cdata;
fmri_fc_gradient_pc1_fslr = fmri_fc_gradient(:, 1);
fmri_fc_gradient_pc2_fslr = fmri_fc_gradient(:, 2);
fmri_fc_gradient_pc1_atlas = fslr_to_atlas(fmri_fc_gradient_pc1_fslr, schaefer_400_atlas_nomid); 
fmri_fc_gradient_pc2_atlas = fslr_to_atlas(fmri_fc_gradient_pc2_fslr, schaefer_400_atlas_nomid); 

clc;
[r, p] = corr(fmri_fc_gradient_pc1_atlas, fpet_schaefer_pc1_atlas);
fprintf("---- fMRI PC1 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(fmri_fc_gradient_pc1_atlas, fpet_schaefer_pc2_atlas);
fprintf("---- fMRI PC1 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(fmri_fc_gradient_pc2_atlas, fpet_schaefer_pc1_atlas);
fprintf("---- fMRI PC2 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(fmri_fc_gradient_pc2_atlas, fpet_schaefer_pc2_atlas);
fprintf("---- fMRI PC2 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

%% 4. Comparison to Multifaceted Gradient
multifaceted_func_gradient_atlas = table2array(readtable('Meng_et_al_Multifaceted_Primary_Gradients.csv'));
multifaceted_func_gradient_fslr = atlas_to_fslr(multifaceted_func_gradient_atlas, glasser_atlas_nomid);

clc;
[r, p] = corr(multifaceted_func_gradient_atlas, fpet_glasser_pc1_atlas);
fprintf("---- Mutifaceted PC1 vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(multifaceted_func_gradient_atlas, fpet_glasser_pc2_atlas);
fprintf("---- Mutifaceted PC1 vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

cifti_write(create_cifti(multifaceted_func_gradient_fslr, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'Meng_et_al_Multifaceted_Primary_Gradients.dtseries.nii');

%% 5. Comparison to CMRGlu
cmrglu_fslr = cifti_read('CMRglu_PVC.group_mean.32k_fs_LR.dtseries.nii').cdata;
cmrglu_roi_mean_atlas = fslr_to_atlas_mean(cmrglu_fslr, glasser_atlas_nomid);
cmrglu_roi_mean_fslr = atlas_to_fslr(cmrglu_roi_mean_atlas, glasser_atlas_nomid);

clc;
[r, p] = corr(cmrglu_roi_mean_atlas, fpet_glasser_pc1_atlas);
fprintf("---- CMRGlu vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(cmrglu_roi_mean_atlas, fpet_glasser_pc2_atlas);
fprintf("---- CMRGlu vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

cifti_write(create_cifti(cmrglu_roi_mean_fslr, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'CMRglu_PVC.group_mean.Glasser_ROI_Mean.dtseries.nii');

%% 6. Comparison to Genetic Expression in Energy Pathways
energy_exp = cifti_read('energy_mean_expression.dscalar.nii');

assert(strcmp(energy_exp.diminfo{2}.maps(1).name, 'glycolysis'));
glycolysis_exp = energy_exp.cdata(:, 1);

assert(strcmp(energy_exp.diminfo{2}.maps(2).name, 'ppp'));
ppp_exp = energy_exp.cdata(:, 2);

assert(strcmp(energy_exp.diminfo{2}.maps(3).name, 'tca'));
tca_exp = energy_exp.cdata(:, 3);

assert(strcmp(energy_exp.diminfo{2}.maps(6).name, 'oxphos'));
oxphos_exp = energy_exp.cdata(:, 6);

assert(strcmp(energy_exp.diminfo{2}.maps(9).name, 'lactate'));
lactate_exp = energy_exp.cdata(:, 9);

for i = 1: 34
    data_atlas = fslr_to_atlas(energy_exp.cdata(:, i), schaefer_400_atlas_nomid);
    [r, p] = corr(data_atlas, fpet_schaefer_pc1_atlas);
    fprintf("---- %s vs fPET PC1: r = %.4f, p = %.5f\n", energy_exp.diminfo{2}.maps(i).name, r, p)
    [r, p] = corr(data_atlas, fpet_schaefer_pc2_atlas);
    fprintf("---- %s vs fPET PC2: r = %.4f, p = %.5f\n", energy_exp.diminfo{2}.maps(i).name, r, p)
end
%% 6.ex. Also try to compare with each gene's expression

x = load('energy_expression_matrix.mat').data;
all_fields = fields(x);
for field_idx = 1:34
    data = getfield(x, all_fields{field_idx});
    for i = 1: size(data, 2)
        [r, p] = corr(data(:, i), fpet_schaefer_pc1_atlas);
        if abs(r) > 0.5
            fprintf("---- %s Gene_%d vs fPET PC1: r = %.4f, p = %.5f\n", all_fields{field_idx}, i, r, p)
        end
        [r, p] = corr(data(:, i), fpet_schaefer_pc2_atlas);
        if abs(r) > 0.6
            fprintf("---- %s Gene_%d vs fPET PC2: r = %.4f, p = %.5f\n", all_fields{field_idx}, i, r, p)
        end
    end
end

%% 7. Comparison to Distance to Paleocortex / Archicortex
geodesic_dist = table2array(readtable('Meng_et_al_Geodesic_Distance.csv'));
archi_dist_atlas = geodesic_dist(:, 1);
paleo_dist_atlas = geodesic_dist(:, 2);
archi_dist_fslr = atlas_to_fslr(archi_dist_atlas, glasser_atlas_nomid);
paleo_dist_fslr = atlas_to_fslr(paleo_dist_atlas, glasser_atlas_nomid);

clc;
[r, p] = corr(archi_dist_atlas, fpet_glasser_pc1_atlas);
fprintf("---- Archicortex Dist vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(archi_dist_atlas, fpet_glasser_pc2_atlas);
fprintf("---- Archicortex Dist vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(paleo_dist_atlas, fpet_glasser_pc1_atlas);
fprintf("---- Paleocortex Dist vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(paleo_dist_atlas, fpet_glasser_pc2_atlas);
fprintf("---- Paleocortex Dist vs fPET PC2: r = %.4f, p = %.4f\n", r, p)

cifti_write(create_cifti(archi_dist_fslr, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'Meng_et_al_Archicortex_Geodesic_Distance.dtseries.nii');

cifti_write(create_cifti(paleo_dist_fslr, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns ...
), 'Meng_et_al_Paleocortex_Geodesic_Distance.dtseries.nii');

%% 8. Comparison to Smoothed Myelin Map
myelin_fslr = cifti_read('Q1-Q6_RelatedValidation210.SmoothedMyelinMap_BC_MSMAll_2_d41_WRN_DeDrift.32k_fs_LR.dscalar.nii').cdata;
myelin_fslr_mean_atlas = fslr_to_atlas_mean(myelin_fslr, glasser_atlas_nomid);
myelin_fslr_mean_fslr = atlas_to_fslr(myelin_fslr_mean_atlas, glasser_atlas_nomid);

[r, p] = corr(myelin_fslr_mean_atlas, fpet_glasser_pc1_atlas);
fprintf("---- Myelin vs fPET PC1: r = %.4f, p = %.4f\n", r, p)

[r, p] = corr(myelin_fslr_mean_atlas, fpet_glasser_pc2_atlas);
fprintf("---- Myelin vs fPET PC2: r = %.4f, p = %.4f\n", r, p)


cifti_write(create_cifti(myelin_fslr_mean_fslr, ...
    'dense', 'both', valid_indices, ...
    'series', [], [], ns...
), 'Glasser_SmoothedMyelinMap_ROI_Mean.dtseries.nii');

function fslr_data = atlas_to_fslr(atlas_data, atlas_nomid)
    fslr_data = zeros(length(atlas_nomid), 1);
    for roi_idx = 1: max(atlas_nomid)
        fslr_data(atlas_nomid == roi_idx) = atlas_data(roi_idx);
    end
end

function atlas_data = fslr_to_atlas(fslr_data_nomid, atlas_nomid)
    assert(length(fslr_data_nomid) == length(atlas_nomid));
    atlas_data = zeros(max(atlas_nomid), 1);
    for roi_idx = 1: max(atlas_nomid)
        atlas_data(roi_idx) = mode(fslr_data_nomid(atlas_nomid == roi_idx));
        assert(all(atlas_data(roi_idx) == fslr_data_nomid(atlas_nomid == roi_idx)));
    end
end

function atlas_data = fslr_to_atlas_mean(fslr_data_nomid, atlas_nomid)
    assert(length(fslr_data_nomid) == length(atlas_nomid));
    atlas_data = zeros(max(atlas_nomid), 1);
    for roi_idx = 1: max(atlas_nomid)
        atlas_data(roi_idx) = mean(fslr_data_nomid(atlas_nomid == roi_idx));
    end
end