% ---- [17 Jun 2024, @Penghui Du]: created this code
% ---- [08 Aug 2024, @Penghui Du]: updated code to make it more generalizable
%
%    This function reads fPET data of each given subject, and plot them
%    together. Use all subjects for default
%
%    - rel_path: relative path to the fPET data. (e.g., 'fPET/PVC.dr3')
%    - func_name: name of fPET data to analyze. (e.g., 'PVC.dr3.native_ds0.1')
%    - t_frame: time per frame (seconds) (e.g., 16 for original data, 48 for ds3)
%    - t_start: the actual time of first frame (min) (e.g., 0 for original data, 30 for excl30)
%    - t_smooth: the size of temporal smoothing kernel. "-1" means no smoothing

func_name_ = 'PVC.excl30.dr3';
rel_path = ['fPET/' func_name_];
func_name = [func_name_ '.native_ds' d_fac];
t_start = 30;
t_frame = 16;
t_smooth = 5;

t_start_sec = floor(t_start * 60 / t_frame) * t_frame;

actual_time = (t_start_sec + (0: T-1) * t_frame) / 60;
tcl = tiledlayout(4, 6);
T = 244;
all_tacs = zeros(27, T);
cnt = 0;
for sub_name_ = sub_name_list
    nexttile(tcl);
    cnt = cnt + 1;
    sub_name = sub_name_{1};
    sub_midwall = cifti_read(fullfile(deriv_dir, 'freesurfer', sub_name, 'surf', 'medial_wall.dtseries.nii')).cdata;
    sub_tac = mean(cifti_read(fullfile(deriv_dir, 'individual_mapping', sub_name, rel_path, [func_name '.dtseries.nii'])).cdata(~sub_midwall, :), 1);

    if t_smooth ~= -1
        sub_tac = filtfilt(ones(1, t_smooth) / t_smooth, 1, sub_tac);
    end

    all_tacs(cnt, 1: length(sub_tac)) = sub_tac;
    fprintf('Processing: subject #%s, Length = %d\n', sub_name, length(sub_tac));
    plot(actual_time, sub_tac);
    xlim([30, 90]);
    ylim([-1000, 1000]);
    title(sub_name);
xlabel('Time / min');
ylabel('Detrended fPET / a.u.');
end

plot(actual_time, all_tacs', 'Color', [0, 0, 0, 0.2]); hold on;

% Calculate mean and standard deviation
tac_group_mean = mean(all_tacs, 1);
tac_group_std = std(all_tacs, 0, 1);
n_subjects = size(all_tacs, 1);

% Calculate t-value with 97.5% confidence
t_value = tinv(0.975, n_subjects-1);

% Calculate Confidence interval
lower_bound = tac_group_mean - t_value * tac_group_std / sqrt(n_subjects);
upper_bound = tac_group_mean + t_value * tac_group_std / sqrt(n_subjects);

% Plot Group-Level Average
plot(actual_time, tac_group_mean, 'b-', 'LineWidth', 2); hold on;

% 绘制置信区间阴影
fill([actual_time, fliplr(actual_time)], [upper_bound, fliplr(lower_bound)], 'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none'); hold on;
% 添加标签和图例
xlim([0, 95]);
ylim([-1200, 1200]);
xlabel('Time / min');
ylabel('Detrended fPET / a.u.');
title(['Time Activity Curves of fPET Data. With 95% Confidence Interval. Using data: ' func_name]);