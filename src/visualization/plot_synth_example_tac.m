% ---- [01 Aug 2025, @Penghui Du]: Plots time activity curves of an example
% parcel in synthetic dataset.

set_up;
snr_append_list = {'', '.SNR1', '.SNR0.1', '.SNR0.05', '.rand_phase1'};
cd(fullfile(deriv_dir, 'individual_mapping', 'sub01', 'Synthetic'));
sub_name = 'sub01';
rel_path = 'Synthetic';
volume_name = 'Schaefer2018_100Parcels_7Networks_order';
individual_vol_to_individual_surf; % Remember to change resampling method to nearest!
parc_subj = cifti_read('Schaefer2018_100Parcels_7Networks_order.native_ds0.1.dtseries.nii').cdata;
parcel1_mask = logical(parc_subj == 1);

num_plots = length(snr_append_list);
figure;

for idx = 1:num_plots
    snr_append = snr_append_list{idx};
    data = cifti_read(['Synth_Schaefer_100Parcels_7Networks' snr_append '.native_ds0.1.dtseries.nii']).cdata;
    parcel_data = data(parcel1_mask, :);  % [vertices x time]

    mean_signal = mean(parcel_data, 1);   % Mean across vertices
    std_signal = std(parcel_data, 0, 1);  % Std across vertices
    timepoints = (0:size(parcel_data, 2)-1) * 16 / 60;

    % Create subplot
    subplot(num_plots, 1, idx);
    hold on;

    % Plot shaded area for std
    fill([timepoints, fliplr(timepoints)], ...
         [mean_signal + std_signal, fliplr(mean_signal - std_signal)], ...
         [0.8 0.8 0.8], 'EdgeColor', 'none');  % Light gray fill

    % Plot mean curve
    plot(timepoints, mean_signal, 'k', 'LineWidth', 1.5);  % Black line
    xlim([0, 237 * 16 / 60]);
    hold off;
end

sgtitle('Parcel 1 Signal Across Different SNRs');
