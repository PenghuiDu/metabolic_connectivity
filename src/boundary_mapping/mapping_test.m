% ---- [16 Jul 2025, @Penghui Du]: Created this code
% 
% This code aims to generate and test multiple group level boundary maps.

%% 1. prec_V4d_compcorr w/ regression: main results for BOLD-fMRI 
try
    clear;
    set_up;
    real_path = 'BOLD/all_ses';
    real_name = 'prec_V4d_compcorr.native_ds0.1';
    sham_path = 'BOLD/all_ses';
    sham_name = 'prec_V4d_compcorr.rand_phase.native_ds0.1';
    ts_smooth = -1;
    filt_time = -1;
    do_regress = true;
    group_mapping;
    mail_to_me('prec_V4d_compcorr w/ regression finished in success.', '');
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end


%% 2. prec_V4d_compcorr w/o regression: showing effects of gradient regression
try
    clear;
    set_up;
    real_path = 'BOLD/all_ses';
    real_name = 'prec_V4d_compcorr.native_ds0.1';
    ts_smooth = -1;
    filt_time = -1;
    do_regress = false;
    group_mapping;
    mail_to_me('prec_V4d_compcorr w/o regression finished in success.', '');
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end


%% 3. prec_V4d w/ regression: showing effects of different preprocessing on fMRI
try
    clear;
    set_up;
    real_path = 'BOLD/all_ses';
    real_name = 'prec_V4d.native_ds0.1';
    sham_path = 'BOLD/all_ses';
    sham_name = 'prec_V4d.rand_phase.native_ds0.1';
    ts_smooth = -1;
    filt_time = -1;
    do_regress = true;
    group_mapping;
    mail_to_me('prec_V4d w/ regression finished in success.', '');
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end


%% 4. prec_V4d_gs w/ regression: showing effects of different preprocessing on fMRI
try
    clear;
    set_up;
    real_path = 'BOLD/all_ses';
    real_name = 'prec_V4d_gs.native_ds0.1';
    sham_path = 'BOLD/all_ses';
    sham_name = 'prec_V4d_gs.rand_phase.native_ds0.1';
    ts_smooth = -1;
    filt_time = -1;
    do_regress = true;
    group_mapping;
    mail_to_me('prec_V4d_gs w/ regression finished in success.', '');
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end
   

%% 5. prec_bet_bpass_pscstd_ts w/ regression, for analyzing dALFF
try
    clear;
    set_up;
    real_path = 'BOLD/all_ses';
    real_name = 'prec_bet_bpass_pscstd_ts.native_ds0.1';
    sham_path = 'BOLD/all_ses';
    sham_name = 'prec_bet_bpass_pscstd_ts.rand_phase.native_ds0.1';
    ts_smooth = -1;
    filt_time = -1;
    do_regress = true;
    group_mapping;
    mail_to_me('prec_bet_bpass_pscstd_ts w/ regression finished in success.', '');
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end


%% 6. PVC.excl30.dr3, w/o Temporal Filtering, 0/6/8/10/12/15 FWHM, w/ and w/o regression: showing effects of regression and smoothing
ts_smooth_list = [-1, 2.55, 3.40, 4.25, 5.10, 6.37]; % No smooth / FWHM 6mm, 8mm, 10mm, 12mm, 15mm
do_regress_list = [false, true];
for ts_smooth = ts_smooth_list
    for do_regress = do_regress_list
        try
            clearvars -except ts_smooth do_regress ts_smooth_list do_regress_list;
            set_up;
            real_path = 'fPET/PVC.excl30.dr3';
            real_name = 'PVC.excl30.dr3.native_ds0.1';
            sham_path = 'fPET/PVC.excl30.dr3.rand_phase2';
            sham_name = 'PVC.excl30.dr3.rand_phase2.native_ds0.1';
            filt_time = -1;
            group_mapping;
            mail_to_me(['PVC.excl30.dr3, w/o temporal filtering, ' num2str(ts_smooth * 2.35) 'mm FWHM, regression=' num2str(do_regress) ' finished in success.'], '');
        catch ME
            mail_to_me(ME.message, getReport(ME));
            rethrow(ME);
        end
    end
end


%% 7. PVC.excl30.dr3, various temporal filtering, 10mm FWHM, w/ regression: Showing effect of different filtering
filt_time_list = [-256, -128, -64, -48, 48, 64, 128, 256];
for filt_time = filt_time_list
    try
        clearvars -except filt_time filt_time_list;
        set_up;
        ts_smooth = 4.25;
        real_path = 'fPET/PVC.excl30.dr3';
        real_name = 'PVC.excl30.dr3.native_ds0.1';
        sham_path = 'fPET/PVC.excl30.dr3.rand_phase2';
        sham_name = 'PVC.excl30.dr3.rand_phase2.native_ds0.1';
        do_regress = true;
        group_mapping;
        mail_to_me(['PVC.excl30.dr3, ' num2str(filt_time) ' temporal filtering, 10mm FWHM, w/regression finished in success.'], '');
    catch ME
        mail_to_me(ME.message, getReport(ME));
        rethrow(ME);
    end
end

%% 8. fPET rand phase sham data test
try
    clear;
    set_up;
    ts_smooth = 4.25;
    do_regress = true;
    real_path = 'fPET/PVC.excl30.dr3.rand_phase1';
    real_name = 'PVC.excl30.dr3.rand_phase1.native_ds0.1';
    sham_path = 'fPET/PVC.excl30.dr3.rand_phase2';
    sham_name = 'PVC.excl30.dr3.rand_phase2.native_ds0.1';
    filt_time = 64;
    group_mapping;
    mail_to_me(['PVC.excl30.dr3.rand_phase1, w/o temporal filtering, ' num2str(ts_smooth * 2.35) 'mm FWHM, regression=' num2str(do_regress) ' finished in success.'], '');
catch ME
    mail_to_me(ME.message, getReport(ME));
    rethrow(ME);
end



%% 9. Reproducibility Test
set_up;
rng(19260817)
rand_idx = randperm(24);
sub_name_lists = {sub_name_list(rand_idx(1:12)), sub_name_list(rand_idx(13:24))};
for group_idx = 1: 2
    try
        clearvars -except group_idx rand_idx sub_name_lists
        set_up;
        specified_sub_name_list = sub_name_lists{group_idx};
        ts_smooth = 4.25;
        real_path = 'fPET/PVC.excl30.dr3';
        real_name = 'PVC.excl30.dr3.native_ds0.1';
        sham_path = 'fPET/PVC.excl30.dr3.rand_phase2';
        sham_name = 'PVC.excl30.dr3.rand_phase2.native_ds0.1';
        group_path = ['fPET/PVC.excl30.dr3.reprod_group' num2str(group_idx)];
        do_regress = true;
        group_mapping;
        mail_to_me(['PVC.excl30.dr3 reproducibility group' num2str(group_idx) ', 10mm temporal filtering, 10mm FWHM, w/regression finished in success.'], '');
    catch ME
        mail_to_me(ME.message, getReport(ME));
        rethrow(ME);
    end
end


%% 9. Synthetic data with different noise levels, w/ and w/o regression
snr_append_list = {'', '.SNR1', '.SNR0.1', '.SNR0.05', '.SNR0.01', '.rand_phase1'};
do_regress_list = [false, true];
started = false;
for snr_append_ = snr_append_list
    snr_append = snr_append_{1};
    for do_regress = do_regress_list
        if strcmp(snr_append, '.rand_phase1') && ~do_regr-\ess
            started = true;
        end
        if ~started
            continue
        end
        try
            clearvars -except snr_append_ snr_append do_regress snr_append_list do_regress_list started;
            set_up;
            ts_smooth = 4.25;
            real_path = 'Synthetic';
            real_name = ['Synth_Schaefer_100Parcels_7Networks' snr_append '.native_ds0.1'];
            sham_path = 'Synthetic';
            sham_name = 'Synth_Schaefer_100Parcels_7Networks.rand_phase2.native_ds0.1';
            group_mapping;
            mail_to_me(['Synth_Schaefer_100Parcels_7Networks' snr_append ', 10mm FWHM, regression=' num2str(do_regress) ' finished in success.'], '');
        catch ME
            mail_to_me(ME.message, getReport(ME));
            rethrow(ME);
        end
    end
end
