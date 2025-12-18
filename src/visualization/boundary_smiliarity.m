% Visualize the similarity of different boundary maps.
%% 1. Group level, test the effect of different spatial / temporal smoothing

cd(fullfile(deriv_dir, 'group_mapping', 'fPET'));
ts_smooth_list = [-1, 2.55, 3.40, 4.25, 5.10, 6.37]; % No smooth / FWHM 6mm, 8mm, 10mm, 12mm, 15mm
filt_time_list = [-256, -128, -64, -48, -1, 48, 64, 128, 256]; % HPF => No Filter => LPF => Sham Test

%% 1.1. Fix spatial smoothing, change temporal filtering
for i = 1: length(filt_time_list)
    filt_time = filt_time_list(i);
    if filt_time > 0
        corr_labels{i} = ['Low Pass 1/' num2str(filt_time) ' Hz'];
    elseif filt_time < -1
        corr_labels{i} = ['High Pass 1/' num2str(abs(filt_time)) ' Hz'];
    else
        corr_labels{i} = 'No Filtering';
    end
end
corr_labels{length(filt_time_list) + 1} = 'Sham Data (Noise)';
corr_mat = zeros(length(filt_time_list) + 1, length(filt_time_list) + 1); % +1 for the sham test
ts_smooth = 4.25;

for i = 1: length(filt_time_list) + 1
    for j = 1: length(filt_time_list) + 1
        if i ~= length(filt_time_list) + 1
            filt_time = filt_time_list(i);
            func_name = 'PVC.excl30.dr3';
            bounds1_dir = 'PVC.excl30.dr3';
            get_appends;
        else
            filt_time = -1;
            func_name = 'PVC.excl30.dr3.rand_phase1';
            bounds1_dir = 'PVC.excl30.dr3.rand_phase1';
            get_appends;
        end
        bounds1_pref = [func_name '.native_ds0.1' filt_append ts_append];
        bounds1_post = 'corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii';

        if j ~= length(filt_time_list) + 1
            filt_time = filt_time_list(j);
            func_name = 'PVC.excl30.dr3';
            bounds2_dir = 'PVC.excl30.dr3';
            get_appends;
        else
            filt_time = -1;
            func_name = 'PVC.excl30.dr3.rand_phase1'; 
            bounds2_dir = 'PVC.excl30.dr3.rand_phase1';
            get_appends;
        end
        bounds2_pref = [func_name '.native_ds0.1' filt_append ts_append];
        bounds2_post = 'corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii';
        corr_mat(i, j) = bounds_similarity(bounds1_dir, bounds1_pref, bounds1_post, bounds2_dir, bounds2_pref, bounds2_post, midwall_mask);
    end
end

heatmap(corr_mat, 'XDisplayLabels', corr_labels, 'YDisplayLabels', corr_labels);
clim([0, 1]);
colormap('parula')
colorbar;


%% 1.2. Fix temporal smoothing, change spatial filtering
% Setting labels

for i = 1: length(ts_smooth_list)
    ts_smooth = ts_smooth_list(i);
    if ts_smooth ~=-1
        corr_labels{i} = ['Smoothing ' num2str(ts_smooth) ' mm'];
    else
        corr_labels{i} = 'No Smoothing';
    end
end
corr_mat = zeros(length(ts_smooth_list), length(ts_smooth_list)); % +1 for the sham test

clear filt_time;
filt_time = -48;
for i = 1: length(ts_smooth_list)
    for j = 1: length(ts_smooth_list)
        
        bounds_dir = 'PVC.excl30.dr3.grads_regressed_whole';
        sham_append = '';
        if filt_time > 0
            filt_append = ['.lpf_1_' num2str(filt_time)];
        elseif filt_time < -1
            filt_append = ['.hpf_1_' num2str(abs(filt_time))];    
        else
            filt_append = '';
        end

        % Load bounds1
        if ts_smooth_list(i) ~= -1
            ts_append1 = ['.ts_smooth' num2str(ts_smooth_list(i))];
        else
            ts_append1 = '';
        end
        bounds1_pref = ['PVC.excl30.dr3.grads_regressed_whole.native_ds0.1' sham_append filt_append ts_append1];
        bounds1_post = 'corr_of_fc.allgrads.regressed_whole.smooth2.55.watershed_edges.avg.dtseries.nii';

        % Load bounds2
        if ts_smooth_list(j) ~= -1
            ts_append2 = ['.ts_smooth' num2str(ts_smooth_list(j))];
        else
            ts_append2 = '';
        end
        bounds2_pref = ['PVC.excl30.dr3.grads_regressed_whole.native_ds0.1' sham_append filt_append ts_append2];
        bounds2_post = 'corr_of_fc.allgrads.regressed_whole.smooth2.55.watershed_edges.avg.dtseries.nii';

        corr_mat(i, j) = bounds_similarity(bounds_dir, bounds1_pref, bounds1_post, bounds_dir, bounds2_pref, bounds2_post);
    end
end

heatmap(corr_mat, 'XDisplayLabels', corr_labels, 'YDisplayLabels', corr_labels);
clim([0, 1]);
colormap('parula')
colorbar;

%% 1.3. Similarity between subjects. Resample all boundary maps to fs_LR_32k then compare
filt_time_list = [-1, 64, -64];
ts_smooth = 4.25;
cnt = 0;
for use_sham = [false, true]
    for i = 1: length(filt_time_list)
        for sub_idx = 1: 27
            if sub_idx == 24
                continue
            end
            cnt = cnt + 1;
            filt_time = filt_time_list(i);
            if filt_time > 0
                corr_labels{cnt} = ['Low Pass 1/' num2str(filt_time) ' Hz'];
            elseif filt_time < -1
                corr_labels{cnt} = ['High Pass 1/' num2str(abs(filt_time)) ' Hz'];
            else
                corr_labels{cnt} = 'No Filtering';
            end
            corr_labels{cnt} = [num2str(sub_idx, 'sub%02d') ' - ' corr_labels{cnt}];
            if use_sham
                corr_labels{cnt} = ['Sham - ' corr_labels{cnt}];
            end
        end
    end
end
corr_mat = zeros(length(corr_labels), length(corr_labels));

cnt_x = 0;
ts_append = ['.ts_smooth' num2str(ts_smooth)];
for use_sham_x = [false, true]
    for i = 1: length(filt_time_list)
        for sub_x = 1: 27
            if sub_x == 24
                continue
            end
            cnt_x = cnt_x + 1;
            cnt_y = 0;
            disp(['---- Processing: ' num2str(sub_x, 'sub%02d')])
    
            for use_sham_y = [false, true]
                for lpf_y = 1: length(filt_time_list)
                    for sub_y = 1: 27
                        if sub_y == 24
                            continue
                        end
                        cnt_y = cnt_y + 1;
                        
                        if use_sham_x
                            sham_append1 = '.rand_phase';
                        else
                            sham_append1 = '';
                        end

                        if use_sham_y
                            sham_append2 = '.rand_phase';
                        else
                            sham_append2 = '';
                        end
    
                        sub_x_dir = fullfile(data_save_dir, num2str(sub_x, 'sub%02d'), 'fPET', 'PVC.excl30.dr3.grads_regressed_whole');
                        sub_y_dir = fullfile(data_save_dir, num2str(sub_y, 'sub%02d'), 'fPET', 'PVC.excl30.dr3.grads_regressed_whole');
                        if filt_time_list(i) > 0
                            filt_append1 = ['.lpf_1_' num2str(filt_time_list(i))];
                        elseif filt_time_list(i) < -1
                            filt_append1 = ['.hpf_1_' num2str(abs(filt_time_list(i)))];    
                        else
                            filt_append1 = '';
                        end
                        if filt_time_list(lpf_y) > 0
                            filt_append2 = ['.lpf_1_' num2str(filt_time_list(lpf_y))];
                        elseif filt_time_list(lpf_y) < -1
                            filt_append2 = ['.hpf_1_' num2str(abs(filt_time_list(lpf_y)))];    
                        else
                            filt_append2 = '';
                        end
        
                        bounds1_seg1 = 'PVC.excl30.dr3.grads_regressed_whole';
                        bounds1_seg2 = [sham_append1 filt_append1 ts_append];
                        bounds1_seg3 = 'corr_of_fc.allgrads.regressed_whole.smooth2.55.watershed_edges.avg.dtseries.nii';
                        bounds2_seg1 = 'PVC.excl30.dr3.grads_regressed_whole';
                        bounds2_seg2 = [sham_append2 filt_append2 ts_append];
                        bounds2_seg3 = 'corr_of_fc.allgrads.regressed_whole.smooth2.55.watershed_edges.avg.dtseries.nii';
                        if ~exist(fullfile(sub_x_dir, [bounds1_seg1 '.fs_LR_32k' bounds1_seg2 '.' bounds1_seg3]), 'file')
                            individual_surf_to_fsLR_nosave(sub_x_dir, bounds1_seg1, bounds1_seg2, bounds1_seg3, num2str(sub_x, 'sub%02d'));
                        end
        
                        if ~exist(fullfile(sub_y_dir, [bounds2_seg1 '.fs_LR_32k' bounds2_seg2 '.' bounds2_seg3]), 'file')
                            individual_surf_to_fsLR_nosave(sub_y_dir, bounds2_seg1, bounds2_seg2, bounds2_seg3, num2str(sub_y, 'sub%02d'));
                        end
        
                        corr_mat(cnt_x, cnt_y) = bounds_similarity( ...
                            sub_x_dir, [bounds1_seg1 '.fs_LR_32k' bounds1_seg2], bounds1_seg3, ...
                            sub_y_dir, [bounds2_seg1 '.fs_LR_32k' bounds2_seg2], bounds2_seg3, midwall_mask);
                    end
                end
            end
        end
    end
end

for i = 1: size(corr_mat, 1)
    corr_mat(i, i) = 0;
end
%% 

filt_time_list = [-1, 64, -64];
ts_smooth = 4.25;
cnt = 0;
for i = 1: length(filt_time_list)
    for sub_idx = 1: 27
        if sub_idx == 24
            continue
        end
        cnt = cnt + 1;
        filt_time = filt_time_list(i);
        if filt_time > 0
            corr_labels{cnt} = ['Low Pass 1/' num2str(filt_time) ' Hz'];
        elseif filt_time < -1
            corr_labels{cnt} = ['High Pass 1/' num2str(abs(filt_time)) ' Hz'];
        else
            corr_labels{cnt} = 'No Filtering';
        end
        corr_labels{cnt} = [num2str(sub_idx, 'sub%02d') ' - ' corr_labels{cnt}];
    end
    if i ~= length(filt_time_list)
        cnt = cnt + 1;
        corr_labels{cnt} = '';
    end
end

heatmap(insert_line(corr_mat, [26, 26, 26]), 'XDisplayLabels', corr_labels, 'YDisplayLabels', corr_labels, 'GridVisible', 'off');
clim([-0.05, 0.1]);
colormap('parula')
colorbar;
%%
for i = 1: 3
    for j = 1: 3
        corr_mat_new(i, j) = mean(corr_mat(i*26-25: i*26, j*26-25: j*26), "all");
    end
end
heatmap(corr_mat_new, 'XDisplayLabels', {'No Filter', 'Low Pass', 'High Pass'}, 'YDisplayLabels', {'No Filter', 'Low Pass', 'High Pass'})
clim([-0.05, 0.1]);
colormap('parula')
colorbar;

%% Test group level
bounds_dirs = {...
    '.', ...
    '.', ...
    '.', ...
    '.', ...
    fullfile(work_dir, 'utils'), ...
};
bounds_prefs = {...
    'prec_V4d_compcorr.native_ds0.1', ...
    'prec_V4d_compcorr.native_ds0.1', ...
    'prec_V4d_gs.native_ds0.1', ...
    'prec_V4d.native_ds0.1', ...
    'Wig_NI2014_RSFCBoundaries_32k_fs_LR' ...
};
bounds_posts = {...
    'corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii', ...
    'corr_of_fc.allgrads.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii', ...
    'corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii', ...
    'corr_of_fc.allgrads.regressed.to_fs_LR_32k.groupmean.smooth2.55.watershed_edges_avg.dtseries.nii' ...
    'dtseries.nii'
};

group_bounds_similarity = zeros(4, 4);
for bounds_1 = 1: 4
    for bounds_2 = 1: 4
        group_bounds_similarity(bounds_1, bounds_2) = bounds_similarity(...
            bounds_dirs{bounds_1}, bounds_prefs{bounds_1}, bounds_posts{bounds_1}, ...
            bounds_dirs{bounds_2}, bounds_prefs{bounds_2}, bounds_posts{bounds_2}, midwall_mask ...
        );
    end
end
heatmap(group_bounds_similarity,...
    'XDisplayLabels', {...
        'CompCor w/ Regress', ...
        'CompCor w/o Regress', ...
        'GSR w/ Regress', ...
        'No Nuisance w/ Regress', ...
    }, ...
    'YDisplayLabels', {...
        'CompCor w/ Regress', ...
        'CompCor w/o Regress', ...
        'GSR w/ Regress', ...
        'No Nuisance w/ Regress', ...
    } ...
)
clim([0, 1]);
colormap(slanCM('coolwarm'))
colorbar;


%% Helper Functions


function bounds = load_bounds(bounds_dir, bounds_pref, bounds_post, midwall_mask)
    if exist(fullfile(bounds_dir, [bounds_pref '.' bounds_post]), 'file')
        bounds = cifti_read(fullfile(bounds_dir, [bounds_pref '.' bounds_post])).cdata(~midwall_mask);
    else
        bounds_l = cifti_read(fullfile(bounds_dir, [bounds_pref '.L.' bounds_post])).cdata;
        bounds_r = cifti_read(fullfile(bounds_dir, [bounds_pref '.R.' bounds_post])).cdata;
        bounds = [bounds_l; bounds_r];
    end
end

function bounds_corr = bounds_similarity(bounds1_dir, bounds1_pref, bounds1_post, bounds2_dir, bounds2_pref, bounds2_post, midwall_mask)
    bounds1 = load_bounds(bounds1_dir, bounds1_pref, bounds1_post, midwall_mask);
    bounds2 = load_bounds(bounds2_dir, bounds2_pref, bounds2_post, midwall_mask);
    bounds_corr = corr(bounds1, bounds2);
end
