gradients = zeros(n_lh_nomid + n_rh_nomid, 8);
gradients(:, 1) = cifti_read('PVC.excl30.dr3.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 1);
gradients(:, 5) = cifti_read('PVC.excl30.dr3.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 2);
gradients(:, 2) = cifti_read('PVC.excl30.dr3.lpf_1_64.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 1);
gradients(:, 6) = cifti_read('PVC.excl30.dr3.lpf_1_64.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 2);
gradients(:, 3) = cifti_read('PVC.excl30.dr3.hpf_1_64.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 1);
gradients(:, 7) = cifti_read('PVC.excl30.dr3.hpf_1_64.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 2);
gradients(:, 4) = cifti_read('PVC.excl30.dr3.rand_phase1.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 1);
gradients(:, 8) = cifti_read('PVC.excl30.dr3.rand_phase1.Glasser_360ROIs.parcel.dw_gradients.dtseries.nii').cdata(:, 2);
%%
gradients_glasser = zeros(360, 8);
for grad_idx = 1: 8
    for parc_idx = 1: 360
        gradients_glasser(parc_idx, grad_idx) = mean(gradients(glasser_atlas_nomid == parc_idx, grad_idx));
    end 
end

grads_corr = abs(corrcoef(gradients_glasser));

heatmap(grads_corr, 'XDisplayLabels', nan(8, 1), 'YDisplayLabels', nan(8, 1), 'CellLabelFormat', '%.2f');
clim([0, 1])
colormap(slanCM('purples'))
colorbar