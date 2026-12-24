%% plot_bias_area_analysis.m
% Plots both Residual Accel Bias & Coast Area graphs directly from the
% outputs of your original run_rocket_ukf_sim.m (no edits or copied UKF code).

clear; clc;

% --- 1. Call your original run_rocket_ukf_sim.m for the 3 GPS-cutoff cases ---
cfg = struct('Pitch_launch_deg',  30, ...
             'Alt_launch_m',      3, ...
             'enable_ground_cal', true, ...
             'gps_cutoff_mode',   'Time After Launch [s]', ...
             'gps_cutoff_value',  0);

[res_gcal, fc] = run_rocket_ukf_sim(cfg, []);       % Ground Cal Only (0 s flight GPS)

cfg.gps_cutoff_value = 10;
[res_10s, ~] = run_rocket_ukf_sim(cfg, fc);         % +10 s Early-Flight Cal (cached fc)

cfg.gps_cutoff_value = 30;
[res_30s, ~] = run_rocket_ukf_sim(cfg, fc);         % +30 s Early-Flight Cal (cached fc)

% --- 2. Pull true Z-axis bias (80 mg = 0.7845 m/s^2) & cutoff values ---
ax_idx      = 3;
t           = fc.time(:)';
t_ign       = fc.T_IGNITION;
t_flt       = t - t_ign;
ba_true     = fc.acc_bias_true(ax_idx, :);
ba_mean     = res_gcal.ba_true_mean(ax_idx);
ba_gcal_cut = res_gcal.ba_at_cutoff(ax_idx);
ba_10s_cut  = res_10s.ba_at_cutoff(ax_idx);
ba_30s_cut  = res_30s.ba_at_cutoff(ax_idx);

% --- 3. Sample UKF ba_est(t) trajectory directly from run_rocket_ukf_sim.m ---
cfg_on = cfg;
cfg_on.gps_cutoff_mode = 'Always ON (No Cutoff)';

t_pad_pts = [0.5, 1:1:9.5];
ba_pad    = zeros(size(t_pad_pts));
for m = 1:numel(t_pad_pts)
    [~, idx]  = min(abs(t - t_pad_pts(m)));
    r_tmp     = run_rocket_ukf_sim(cfg_on, slice_fc(fc, idx));
    ba_pad(m) = r_tmp.ba_final(ax_idx);
end

t_flt_end = min(t_ign + 30, t(end));
t_ef_pts  = (t_ign + 1):2:(t_flt_end - 1);
ba_ef     = zeros(size(t_ef_pts));
for m = 1:numel(t_ef_pts)
    [~, idx] = min(abs(t - t_ef_pts(m)));
    r_tmp    = run_rocket_ukf_sim(cfg_on, slice_fc(fc, idx));
    ba_ef(m) = r_tmp.ba_final(ax_idx);
end

% Assemble full curves (UKF bias stays constant once GPS cuts off)
t_gcal_curve  = [0, t_pad_pts, t_ign, t(end)];
ba_gcal_curve = [0, ba_pad,    ba_gcal_cut, ba_gcal_cut];

t_30s_curve   = [0, t_pad_pts, t_ign,       t_ef_pts, t_flt_end,  t(end)];
ba_30s_curve  = [0, ba_pad,    ba_gcal_cut, ba_ef,    ba_30s_cut, ba_30s_cut];

% --- 4. Compute Coast-Phase Residual Bias |Delta b_a(t)| & Integrated Areas ---
idx_flt = (t_flt >= 0);
idx_c10 = (t_flt >= 10);
idx_c30 = (t_flt >= 30);

t_flt_vec     = t_flt(idx_flt);
t_c10_vec     = t_flt(idx_c10);
t_c30_vec     = t_flt(idx_c30);

res_nocal_flt = abs(ba_true(idx_flt));
res_gcal_flt  = abs(ba_true(idx_flt) - ba_gcal_cut);
res_10s_c     = abs(ba_true(idx_c10) - ba_10s_cut);
res_30s_c     = abs(ba_true(idx_c30) - ba_30s_cut);

area_nocal = trapz(t_flt_vec, res_nocal_flt);
area_gcal  = trapz(t_flt_vec, res_gcal_flt);
area_10s   = trapz(t_c10_vec, res_10s_c);
area_30s   = trapz(t_c30_vec, res_30s_c);

pct_gcal = 100 * (1 - area_gcal / area_nocal);
pct_10s  = 100 * (1 - area_10s  / area_nocal);
pct_30s  = 100 * (1 - area_30s  / area_nocal);

% --- 5. Plot the Two Panels ---
figure('Color', 'w', 'Position', [80, 120, 1280, 560], ...
       'Name', 'Residual Accel Bias & Coast Area Analysis');
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'How Reducing Bias Difference \Deltab_a(t) Shrinks Integrated Velocity & Position Error', ...
      'FontSize', 14, 'FontWeight', 'bold', 'Color', [0.08, 0.16, 0.36]);

% ==================== PANEL A: Mean + Variable Bias vs UKF ====================
ax1 = nexttile; hold(ax1, 'on'); grid(ax1, 'on'); ax1.GridAlpha = 0.25;

yMaxA = max([ba_true, ba_gcal_curve, ba_30s_curve, 1.0]) * 1.12;
patch(ax1, [0, t_ign, t_ign, 0], [0, 0, yMaxA, yMaxA], [0.90, 0.94, 0.99], ...
      'EdgeColor', 'none', 'FaceAlpha', 0.65, 'HandleVisibility', 'off');
xline(ax1, t_ign, ':', 'Color', [0.35, 0.35, 0.40], 'LineWidth', 1.3, 'HandleVisibility', 'off');
text(ax1, t_ign/2, 0.15, {'Pad', 'Cal'}, 'HorizontalAlignment', 'center', ...
     'FontWeight', 'bold', 'FontSize', 10, 'Color', [0.12, 0.26, 0.48]);

t_post  = t(idx_flt);
bt_post = ba_true(idx_flt);
bg_post = ba_gcal_cut * ones(size(t_post));
fill(ax1, [t_post, fliplr(t_post)], [bt_post, fliplr(bg_post)], [0.93, 0.56, 0.32], ...
     'FaceAlpha', 0.22, 'EdgeColor', 'none', 'HandleVisibility', 'off');

plot(ax1, [0, t(end)], [ba_mean, ba_mean], '--', 'Color', [0.45, 0.48, 0.52], ...
     'LineWidth', 1.5, 'DisplayName', 'Mean Bias b_{a,mean}');
plot(ax1, t, ba_true, '-', 'Color', [0.78, 0.08, 0.08], ...
     'LineWidth', 2.0, 'DisplayName', 'True b_a(t) = b_{mean} + \beta_{GM}(t)');
plot(ax1, t_gcal_curve, ba_gcal_curve, '-.', 'Color', [0.85, 0.45, 0.12], ...
     'LineWidth', 2.0, 'DisplayName', 'UKF b_{a,est} (Ground Cal Only)');
plot(ax1, t_30s_curve, ba_30s_curve, '-', 'Color', [0.14, 0.48, 0.28], ...
     'LineWidth', 2.0, 'DisplayName', 'UKF b_{a,est} (Ground + Early-Flt)');

text(ax1, 22, 0.48, {'Residual Difference', '\Deltab_a = b_a - b_{a,est}'}, ...
     'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9.5, ...
     'Color', [0.70, 0.32, 0.06], 'BackgroundColor', [1, 0.99, 0.96], ...
     'EdgeColor', [0.82, 0.46, 0.18], 'LineWidth', 1.0, 'Margin', 4);

xlim(ax1, [0, t(end)]); ylim(ax1, [0, yMaxA]);
xlabel(ax1, 'Mission Time t [s]', 'FontWeight', 'bold');
ylabel(ax1, 'Accel Bias [m/s^2]', 'FontWeight', 'bold');
title(ax1, 'A. Mean + Variable Bias vs. UKF Estimate', 'FontWeight', 'bold');
legend(ax1, 'Location', 'southeast', 'FontSize', 8.5);

% ==================== PANEL B: Area Under Residual Bias ====================
ax2 = nexttile; hold(ax2, 'on'); grid(ax2, 'on'); ax2.GridAlpha = 0.25;

fill(ax2, [t_flt_vec, fliplr(t_flt_vec)], [res_nocal_flt, zeros(size(t_flt_vec))], ...
     [0.92, 0.62, 0.62], 'FaceAlpha', 0.45, 'EdgeColor', [0.75, 0.08, 0.08], 'LineWidth', 1.8, ...
     'DisplayName', sprintf('No Cal: Area=%.1f m/s \\rightarrow %.1f m', area_nocal, res_gcal.R_imp_imu));

fill(ax2, [t_flt_vec, fliplr(t_flt_vec)], [res_gcal_flt, zeros(size(t_flt_vec))], ...
     [0.94, 0.56, 0.25], 'FaceAlpha', 0.55, 'EdgeColor', [0.82, 0.42, 0.10], 'LineWidth', 1.6, ...
     'DisplayName', sprintf('Ground Cal: -%.0f%% Area \\rightarrow %.1f m', pct_gcal, res_gcal.R_imp_ukf));

fill(ax2, [t_c10_vec, fliplr(t_c10_vec)], [res_10s_c, zeros(size(t_c10_vec))], ...
     [0.24, 0.52, 0.80], 'FaceAlpha', 0.65, 'EdgeColor', [0.12, 0.35, 0.65], 'LineWidth', 1.6, ...
     'DisplayName', sprintf('+10 s Early-Flt: -%.0f%% Area \\rightarrow %.1f m', pct_10s, res_10s.R_imp_ukf));

fill(ax2, [t_c30_vec, fliplr(t_c30_vec)], [res_30s_c, zeros(size(t_c30_vec))], ...
     [0.14, 0.52, 0.30], 'FaceAlpha', 0.75, 'EdgeColor', [0.08, 0.38, 0.18], 'LineWidth', 1.6, ...
     'DisplayName', sprintf('+30 s Early-Flt: -%.0f%% Area \\rightarrow %.2f m', pct_30s, res_30s.R_imp_ukf));

text(ax2, 14, 0.44, {'Uncalibrated Bias Area', '(Mean + Variable Bias)', '\Rightarrow \deltav = \int |\Deltab_a| dt'}, ...
     'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9.5, ...
     'Color', [0.70, 0.08, 0.08], 'BackgroundColor', [1, 0.97, 0.97], ...
     'EdgeColor', [0.75, 0.12, 0.12], 'LineWidth', 1.0, 'Margin', 4);

xlim(ax2, [0, t_flt_vec(end)]); ylim(ax2, [0, max(res_nocal_flt) * 1.45]);
xlabel(ax2, 'Flight Time After Ignition [s]', 'FontWeight', 'bold');
ylabel(ax2, 'Residual Bias |\Deltab_a(t)| [m/s^2]', 'FontWeight', 'bold');
title(ax2, 'B. Area Under Residual Bias (Coast Error)', 'FontWeight', 'bold');
legend(ax2, 'Location', 'northeast', 'FontSize', 8.5);

% --- Tiny helper to pass a prefix of cached flight data into run_rocket_ukf_sim ---
function fc_s = slice_fc(fc, idx)
    fc_s = fc;
    fc_s.time          = fc.time(1:idx);
    fc_s.f_meas        = fc.f_meas(:, 1:idx);
    fc_s.w_meas        = fc.w_meas(:, 1:idx);
    fc_s.gps_lla_deg   = fc.gps_lla_deg(:, 1:idx);
    fc_s.gps_new_fix   = fc.gps_new_fix(1:idx);
    fc_s.true_lat_deg  = fc.true_lat_deg(1:idx);
    fc_s.true_lon_deg  = fc.true_lon_deg(1:idx);
    fc_s.true_alt_m    = fc.true_alt_m(1:idx);
    fc_s.is_pad        = fc.is_pad(1:idx);
    fc_s.acc_bias_true = fc.acc_bias_true(:, 1:idx);
    fc_s.True_N        = fc.True_N(1:idx);
    fc_s.True_E        = fc.True_E(1:idx);
    fc_s.True_D        = fc.True_D(1:idx);
end