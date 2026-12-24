%% =========================================================================
%  RUN_MONTE_CARLO_100  —  100-Run Monte Carlo Dispersion & Spread Analysis
% =========================================================================
%  Runs your 6-DOF Sounding Rocket + 16-State ES-UKF simulation 100 times
%  while varying:
%    1. Launch Pitch Angle (theta_0)
%    2. Atmospheric Mean Wind + 3-Axis Wind Turbulence (1st-order Gauss-Markov)
%    3. Fresh IMU (STIM210 + MPU-9250) & 2 Hz GPS stochastic realizations
%
%  Requirements:
%    Place this file in the same folder as:
%      - run_rocket_ukf_sim.m (updated wind-capable version)
%      - rocketFlightDynamics.m
%      - rocketAeroTables.m
%
%  Usage:
%    >> run_monte_carlo_100
% =========================================================================

clear; clc; close all;

%% 1. MONTE CARLO CONFIGURATION (EDIT THESE AS NEEDED)
N_runs               = 100;         % Total number of Monte Carlo runs
master_seed          = 2026;        % Reproducible random seed
use_parallel         = true;        % Uses parfor automatically if Parallel Toolbox is installed

% --- Launch Pitch Angle Variation ---
pitch_dist_mode      = 'normal';    % 'normal' or 'uniform'
pitch_nom_deg        = 30.0;        % Nominal launch pitch [deg]
pitch_sigma_deg      = 1.0;         % 1-sigma pitch spread if 'normal' [deg] (e.g., 30 +/- 3 deg 3-sigma)
pitch_range_deg      = [27.0, 33.0];% [min, max] if 'uniform' [deg]
Alt_launch_m         = 3.0;         % Launch pad altitude [m]

% --- Wind & Wind Turbulence Variation (NED Frame) ---
wind_mean_horiz_sig  = 3.0;         % 1-sigma steady North/East wind per run [m/s]
wind_mean_vert_sig   = 0.3;         % 1-sigma steady vertical wind per run [m/s]
turb_sigma_range     = [0.5, 3.0];  % Horizontal turbulence 1-sigma range per run [m/s] (uniform)
wind_turb_tau        = 2.0;         % Gauss-Markov turbulence correlation time [s]

% --- Navigation / GNSS-Denial Scenario ---
enable_ground_cal    = true;                   % 10 s Pad GPS+IMU calibration
gps_cutoff_mode      = 'Time After Launch [s]';% 'Time After Launch [s]' | 'Range from Target [m]' | 'Always ON (No Cutoff)'
gps_cutoff_value     = 10.0;                   % e.g., 10 s in-flight GPS, then IMU coast

% --- Verify required files ---
if exist('run_rocket_ukf_sim', 'file') ~= 2 || exist('rocketFlightDynamics', 'file') ~= 2
    error('Place run_monte_carlo_100.m in the folder containing run_rocket_ukf_sim.m and rocketFlightDynamics.m.');
end

%% 2. PRE-SAMPLE ALL 100 MONTE CARLO INPUTS (REPRODUCIBLE)
rng(master_seed, 'twister');

if strcmpi(pitch_dist_mode, 'uniform')
    pitch_samples = pitch_range_deg(1) + (pitch_range_deg(2) - pitch_range_deg(1)) * rand(N_runs, 1);
else
    pitch_samples = pitch_nom_deg + pitch_sigma_deg * randn(N_runs, 1);
    pitch_samples = min(max(pitch_samples, 5.0), 85.0);
end

% Steady wind vector in NED [W_N, W_E, W_D] for each run
wind_mean_samples = [ ...
    wind_mean_horiz_sig * randn(N_runs, 1), ...
    wind_mean_horiz_sig * randn(N_runs, 1), ...
    wind_mean_vert_sig  * randn(N_runs, 1) ];

% Turbulence 1-sigma intensity [m/s] varied across runs
turb_sig_samples = turb_sigma_range(1) + (turb_sigma_range(2) - turb_sigma_range(1)) * rand(N_runs, 1);

% Independent RNG seed per run (safe for both for and parfor)
run_seeds = master_seed * 1000 + (1:N_runs)';

%% 3. PREALLOCATE OUTPUT ARRAYS
true_N_end      = nan(N_runs, 1);
true_E_end      = nan(N_runs, 1);
true_range_m    = nan(N_runs, 1);
apogee_m        = nan(N_runs, 1);
t_flight_s      = nan(N_runs, 1);
max_alpha_deg   = nan(N_runs, 1);
wind_rms_horiz  = nan(N_runs, 1);

dE_ukf          = nan(N_runs, 1);
dN_ukf          = nan(N_runs, 1);
R_ukf           = nan(N_runs, 1);
R_ukf_3sig      = nan(N_runs, 1);

dE_imu          = nan(N_runs, 1);
dN_imu          = nan(N_runs, 1);
R_imu           = nan(N_runs, 1);
pct_red         = nan(N_runs, 1);
status_ok       = false(N_runs, 1);

%% 4. CHECK PARALLEL POOL AVAILABILITY
has_par = use_parallel && license('test', 'Distrib_Computing_Toolbox') && exist('parpool', 'file') == 2;
if has_par
    try
        pool = gcp('nocreate');
        if isempty(pool)
            fprintf('Starting parallel pool for faster %d-run execution...\n', N_runs);
            parpool;
        end
    catch
        has_par = false;
    end
end

fprintf('=========================================================================\n');
fprintf('  STARTING %d-RUN MONTE CARLO DISPERSION SIMULATION\n', N_runs);
fprintf('  Pitch: %.1f deg (%s) | Mean Wind 1-sig: %.1f m/s | Turb: %.1f-%.1f m/s\n', ...
        pitch_nom_deg, pitch_dist_mode, wind_mean_horiz_sig, turb_sigma_range(1), turb_sigma_range(2));
fprintf('  Nav: GroundCal=%d | GPS Cutoff: %s = %.1f | Parallel=%d\n', ...
        enable_ground_cal, gps_cutoff_mode, gps_cutoff_value, has_par);
fprintf('=========================================================================\n');

t_mc_start = tic;

if has_par
    parfor k = 1:N_runs
        cfg = struct();
        cfg.Pitch_launch_deg    = pitch_samples(k);
        cfg.Alt_launch_m        = Alt_launch_m;
        cfg.enable_ground_cal   = enable_ground_cal;
        cfg.gps_cutoff_mode     = gps_cutoff_mode;
        cfg.gps_cutoff_value    = gps_cutoff_value;
        cfg.wind_ned_mean       = wind_mean_samples(k, :)';
        cfg.wind_turb_sigma     = [turb_sig_samples(k); turb_sig_samples(k); 0.5 * turb_sig_samples(k)];
        cfg.wind_turb_tau       = wind_turb_tau;
        cfg.enforce_alpha_limit = false; % Allow transient low-speed gust without aborting flight
        cfg.rng_seed            = run_seeds(k);
        cfg.verbose             = false;

        try
            [res, ~] = run_rocket_ukf_sim(cfg, [], @(msg) []);
            if strcmp(res.stop_reason, 'ground impact') && isfinite(res.R_imp_ukf)
                true_N_end(k)     = res.true_N_end;
                true_E_end(k)     = res.true_E_end;
                true_range_m(k)   = res.true_downrange_m;
                apogee_m(k)       = res.apogee_m;
                t_flight_s(k)     = res.t_flight_total;
                max_alpha_deg(k)  = res.max_alpha_deg;
                wind_rms_horiz(k) = hypot(res.wind_ned_rms(1), res.wind_ned_rms(2));

                dE_ukf(k)         = res.dE_imp_ukf;
                dN_ukf(k)         = res.dN_imp_ukf;
                R_ukf(k)          = res.R_imp_ukf;
                R_ukf_3sig(k)     = res.R_ukf_3sig_h;

                dE_imu(k)         = res.dE_imp_imu;
                dN_imu(k)         = res.dN_imp_imu;
                R_imu(k)          = res.R_imp_imu;
                pct_red(k)        = res.pct_reduction;
                status_ok(k)      = true;
            end
        catch
            status_ok(k) = false;
        end
    end
else
    for k = 1:N_runs
        t_run = tic;
        cfg = struct();
        cfg.Pitch_launch_deg    = pitch_samples(k);
        cfg.Alt_launch_m        = Alt_launch_m;
        cfg.enable_ground_cal   = enable_ground_cal;
        cfg.gps_cutoff_mode     = gps_cutoff_mode;
        cfg.gps_cutoff_value    = gps_cutoff_value;
        cfg.wind_ned_mean       = wind_mean_samples(k, :)';
        cfg.wind_turb_sigma     = [turb_sig_samples(k); turb_sig_samples(k); 0.5 * turb_sig_samples(k)];
        cfg.wind_turb_tau       = wind_turb_tau;
        cfg.enforce_alpha_limit = false;
        cfg.rng_seed            = run_seeds(k);
        cfg.verbose             = false;

        try
            [res, ~] = run_rocket_ukf_sim(cfg, [], @(msg) []);
            if strcmp(res.stop_reason, 'ground impact') && isfinite(res.R_imp_ukf)
                true_N_end(k)     = res.true_N_end;
                true_E_end(k)     = res.true_E_end;
                true_range_m(k)   = res.true_downrange_m;
                apogee_m(k)       = res.apogee_m;
                t_flight_s(k)     = res.t_flight_total;
                max_alpha_deg(k)  = res.max_alpha_deg;
                wind_rms_horiz(k) = hypot(res.wind_ned_rms(1), res.wind_ned_rms(2));

                dE_ukf(k)         = res.dE_imp_ukf;
                dN_ukf(k)         = res.dN_imp_ukf;
                R_ukf(k)          = res.R_imp_ukf;
                R_ukf_3sig(k)     = res.R_ukf_3sig_h;

                dE_imu(k)         = res.dE_imp_imu;
                dN_imu(k)         = res.dN_imp_imu;
                R_imu(k)          = res.R_imp_imu;
                pct_red(k)        = res.pct_reduction;
                status_ok(k)      = true;
            end
        catch ME
            fprintf('  [WARN] Run %3d failed: %s\n', k, ME.message);
            status_ok(k) = false;
        end

        if mod(k, 5) == 0 || k == 1 || k == N_runs
            elapsed = toc(t_mc_start);
            eta_s   = (elapsed / k) * (N_runs - k);
            fprintf('  Run %3d/%3d | Pitch=%5.2f deg | Turb=%4.2f m/s | TrueR=%7.1f m | IMU=%6.1f m | UKF=%5.2f m | ETA: %.0f s\n', ...
                    k, N_runs, pitch_samples(k), turb_sig_samples(k), true_range_m(k), R_imu(k), R_ukf(k), eta_s);
        end
    end
end

total_wall_s = toc(t_mc_start);

%% 5. FILTER VALID RUNS & COMPUTE DISPERSION STATISTICS
ok = status_ok;
N_ok = sum(ok);
if N_ok < 3
    error('Too few valid runs (%d/%d) to compute dispersion statistics.', N_ok, N_runs);
end

% Extract valid subsets
p_ok     = pitch_samples(ok);
wN_ok    = wind_mean_samples(ok, 1);
wE_ok    = wind_mean_samples(ok, 2);
turb_ok  = turb_sig_samples(ok);
N_imp    = true_N_end(ok);
E_imp    = true_E_end(ok);
dE_u     = dE_ukf(ok);
dN_u     = dN_ukf(ok);
Ru       = R_ukf(ok);
R3s      = R_ukf_3sig(ok);
dE_i     = dE_imu(ok);
dN_i     = dN_imu(ok);
Ri       = R_imu(ok);

% True ballistic dispersion relative to mean impact point
mean_N   = mean(N_imp);
mean_E   = mean(E_imp);
rel_N    = N_imp - mean_N;
rel_E    = E_imp - mean_E;
R_ball   = hypot(rel_E, rel_N);

cep50_ball = median(R_ball);
cep95_ball = prctile_local(R_ball, 95);
cep50_ukf  = median(Ru);
cep95_ukf  = prctile_local(Ru, 95);
cep50_imu  = median(Ri);
cep95_imu  = prctile_local(Ri, 95);
pct_in_3s  = 100 * mean(Ru <= R3s);

fprintf('\n=========================================================================\n');
fprintf('  MONTE CARLO SUMMARY (%d/%d valid runs | Completed in %.1f s)\n', N_ok, N_runs, total_wall_s);
fprintf('=========================================================================\n');
fprintf('  1. TRUE BALLISTIC IMPACT SPREAD (Pitch + Wind Turbulence):\n');
fprintf('     Mean Impact (N, E) : (%.1f m, %+.1f m)\n', mean_N, mean_E);
fprintf('     1-Sigma (dN, dE)   : (%.1f m, %.1f m)\n', std(rel_N), std(rel_E));
fprintf('     Ballistic CEP50    : %.1f m   |   CEP95: %.1f m   |   Max: %.1f m\n', ...
        cep50_ball, cep95_ball, max(R_ball));
fprintf('-------------------------------------------------------------------------\n');
fprintf('  2. NAVIGATION ESTIMATION SPREAD (Relative to Each Run True Impact):\n');
fprintf('     Pure IMU   -> Mean: %6.2f m | CEP50: %6.2f m | CEP95: %6.2f m | Max: %6.2f m\n', ...
        mean(Ri), cep50_imu, cep95_imu, max(Ri));
fprintf('     16-St UKF  -> Mean: %6.2f m | CEP50: %6.2f m | CEP95: %6.2f m | Max: %6.2f m\n', ...
        mean(Ru), cep50_ukf, cep95_ukf, max(Ru));
fprintf('     UKF 3-Sig  -> Mean Predicted 3-sigma: %.2f m | Runs Inside 3-sig: %.1f%%\n', ...
        mean(R3s), pct_in_3s);
fprintf('     Mean Reduction vs Pure IMU: %.2f%%\n', 100*(1 - mean(Ru)/mean(Ri)));
fprintf('=========================================================================\n\n');

%% 6. SAVE DATA (.MAT & .CSV)
T_mc = table((1:N_runs)', status_ok, pitch_samples, wind_mean_samples(:,1), wind_mean_samples(:,2), ...
             turb_sig_samples, true_N_end, true_E_end, true_range_m, apogee_m, ...
             dE_imu, dN_imu, R_imu, dE_ukf, dN_ukf, R_ukf, R_ukf_3sig, max_alpha_deg, ...
             'VariableNames', {'Run','Valid','Pitch_deg','WindN_mps','WindE_mps','TurbSigma_mps', ...
             'TrueN_m','TrueE_m','TrueRange_m','Apogee_m', ...
             'IMU_dE_m','IMU_dN_m','IMU_Miss_m','UKF_dE_m','UKF_dN_m','UKF_Miss_m','UKF_3sig_m','MaxAlpha_deg'});

save('MC100_Results.mat', 'T_mc', 'N_runs', 'pitch_samples', 'wind_mean_samples', 'turb_sig_samples', ...
     'true_N_end', 'true_E_end', 'dE_ukf', 'dN_ukf', 'R_ukf', 'R_ukf_3sig', 'dE_imu', 'dN_imu', 'R_imu');
writetable(T_mc, 'MC100_Summary.csv');
fprintf('Saved MC100_Results.mat and MC100_Summary.csv.\n');

%% 7. FIGURE 1: 2x2 MASTER DISPERSION SPREAD DASHBOARD
th = linspace(0, 2*pi, 360);

fig1 = figure('Name', '100-Run Monte Carlo Impact Spread & Dispersion', ...
              'Color', 'w', 'Position', [60, 50, 1420, 860]);
tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% --- Subplot (1,1): True Ballistic Impact Spread on Ground ---
nexttile; hold on; grid on; axis equal;
[ex95, ey95]   = cov_ellipse_2d(rel_E, rel_N, 5.9915);  % 95% chi2(2)
[ex997, ey997] = cov_ellipse_2d(rel_E, rel_N, 11.8290); % 99.7% (3-sigma equiv)
plot(ex997, ey997, '--', 'Color', [0.35, 0.35, 0.45], 'LineWidth', 1.4, 'DisplayName', '99.7% Covariance Ellipse');
plot(ex95,  ey95,  '-',  'Color', [0.10, 0.35, 0.75], 'LineWidth', 1.8, 'DisplayName', '95% Covariance Ellipse');
plot(cep50_ball*cos(th), cep50_ball*sin(th), ':', 'Color', [0.85, 0.20, 0.15], 'LineWidth', 1.8, ...
     'DisplayName', sprintf('CEP50 = %.1f m', cep50_ball));
sc1 = scatter(rel_E, rel_N, 34, p_ok, 'filled', 'MarkerEdgeColor', [0.15 0.15 0.15], ...
              'LineWidth', 0.4, 'DisplayName', sprintf('100 Flights (N=%d)', N_ok));
plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 2.0, 'DisplayName', 'Mean Impact');
cb1 = colorbar; cb1.Label.String = 'Launch Pitch [deg]';
colormap(gca, turbo);
xlabel('\DeltaEast from Mean Impact [m]', 'FontWeight', 'bold');
ylabel('\DeltaNorth from Mean Impact [m]', 'FontWeight', 'bold');
title(sprintf('1. True Ballistic Impact Spread (Pitch + Wind Turb)\n\\sigma_N = %.1f m, \\sigma_E = %.1f m, CEP95 = %.1f m', ...
      std(rel_N), std(rel_E), cep95_ball), 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 8.5);

% --- Subplot (1,2): Navigation Error Spread (Pure IMU vs ES-UKF) ---
nexttile; hold on; grid on; axis equal;
[ix95, iy95] = cov_ellipse_2d(dE_i, dN_i, 5.9915);
[ux95, uy95] = cov_ellipse_2d(dE_u, dN_u, 5.9915);
fill(mean(R3s)*cos(th), mean(R3s)*sin(th), [0.20, 0.72, 0.35], 'FaceAlpha', 0.10, ...
     'EdgeColor', [0.12, 0.55, 0.22], 'LineStyle', '--', 'LineWidth', 1.7, ...
     'DisplayName', sprintf('Mean UKF 3\\sigma (R=%.1f m)', mean(R3s)));
plot(ix95, iy95, '--', 'Color', [0.85, 0.38, 0.05], 'LineWidth', 1.6, 'DisplayName', 'Pure IMU 95% Ellipse');
scatter(dE_i, dN_i, 28, [0.92, 0.48, 0.10], '^', 'filled', 'MarkerFaceAlpha', 0.65, ...
        'DisplayName', sprintf('Pure IMU (CEP50=%.1f m)', cep50_imu));
plot(ux95, uy95, '-', 'Color', [0.85, 0.10, 0.10], 'LineWidth', 1.6, 'DisplayName', 'UKF 95% Ellipse');
scatter(dE_u, dN_u, 30, [0.85, 0.10, 0.10], 'd', 'filled', 'MarkerFaceAlpha', 0.80, ...
        'DisplayName', sprintf('16-State ES-UKF (CEP50=%.1f m)', cep50_ukf));
scatter(0, 0, 80, 'b', 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', 'True Impact (0,0)');
xlabel('Nav Cross-Range Error \DeltaEast [m]', 'FontWeight', 'bold');
ylabel('Nav Down-Range Error \DeltaNorth [m]', 'FontWeight', 'bold');
title(sprintf('2. Navigation Miss Spread: Pure IMU vs ES-UKF\nMean Reduction: %.1f%% | Inside 3\\sigma: %.1f%%', ...
      100*(1 - mean(Ru)/mean(Ri)), pct_in_3s), 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 8.2);

% --- Subplot (2,1): Zoomed ES-UKF Impact Error Spread ---
nexttile; hold on; grid on; axis equal;
fill(mean(R3s)*cos(th), mean(R3s)*sin(th), [0.20, 0.72, 0.35], 'FaceAlpha', 0.10, ...
     'EdgeColor', [0.12, 0.55, 0.22], 'LineStyle', '--', 'LineWidth', 1.8, ...
     'DisplayName', sprintf('Mean UKF 3\\sigma (%.1f m)', mean(R3s)));
plot(cep95_ukf*cos(th), cep95_ukf*sin(th), '-', 'Color', [0.10, 0.35, 0.75], 'LineWidth', 1.7, ...
     'DisplayName', sprintf('UKF CEP95 (%.1f m)', cep95_ukf));
plot(cep50_ukf*cos(th), cep50_ukf*sin(th), ':', 'Color', [0.85, 0.10, 0.10], 'LineWidth', 1.8, ...
     'DisplayName', sprintf('UKF CEP50 (%.1f m)', cep50_ukf));
scatter(dE_u, dN_u, 36, turb_ok, 'd', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4, ...
        'DisplayName', 'UKF Impact Errors');
scatter(0, 0, 85, 'b', 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', 'True Impact (0,0)');
cb3 = colorbar; cb3.Label.String = 'Wind Turbulence \sigma_{turb} [m/s]';
colormap(gca, parula);
lim_z = max([cep95_ukf * 1.4, max(Ru) * 1.15, mean(R3s) * 1.08]);
xlim([-lim_z, lim_z]); ylim([-lim_z, lim_z]);
xlabel('UKF Cross-Range Error \DeltaEast [m]', 'FontWeight', 'bold');
ylabel('UKF Down-Range Error \DeltaNorth [m]', 'FontWeight', 'bold');
title(sprintf('3. Zoomed ES-UKF Spread (Colored by Wind Turbulence)\nMean = %.2f m, CEP50 = %.2f m, CEP95 = %.2f m', ...
      mean(Ru), cep50_ukf, cep95_ukf), 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 8.2);

% --- Subplot (2,2): Distribution of Impact Miss Radii ---
nexttile; hold on; grid on;
edges = logspace(log10(max(min(Ru)*0.8, 0.5)), log10(max(Ri)*1.15), 28);
histogram(Ri, edges, 'FaceColor', [0.92, 0.48, 0.10], 'FaceAlpha', 0.60, 'EdgeColor', 'k', ...
          'DisplayName', sprintf('Pure IMU (Median = %.1f m)', cep50_imu));
histogram(Ru, edges, 'FaceColor', [0.85, 0.12, 0.12], 'FaceAlpha', 0.72, 'EdgeColor', 'k', ...
          'DisplayName', sprintf('ES-UKF (Median = %.1f m)', cep50_ukf));
xline(cep50_imu, '--', 'Color', [0.70, 0.30, 0.00], 'LineWidth', 1.8, 'HandleVisibility', 'off');
xline(cep50_ukf, '--', 'Color', [0.65, 0.05, 0.05], 'LineWidth', 1.8, 'HandleVisibility', 'off');
set(gca, 'XScale', 'log');
xlabel('Horizontal Impact Miss Radius [m] (Log Scale)', 'FontWeight', 'bold');
ylabel('Number of Monte Carlo Runs', 'FontWeight', 'bold');
title('4. Impact Miss Radius Histogram (Pure IMU vs ES-UKF)', 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 9);

sgtitle(sprintf('80 mm Guided Rocket — %d-Run Monte Carlo Dispersion (Pitch \\pm %.1f^\\circ, Wind & Turbulence)', ...
        N_ok, pitch_sigma_deg), 'FontSize', 14, 'FontWeight', 'bold');

exportgraphics(fig1, 'MC100_Dispersion_Spread.png', 'Resolution', 250);

%% 8. FIGURE 2: PARAMETRIC SENSITIVITY (PITCH & WIND TURBULENCE)
fig2 = figure('Name', 'Monte Carlo Sensitivity: Pitch & Wind Turbulence', ...
              'Color', 'w', 'Position', [120, 120, 1280, 500]);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile; hold on; grid on;
scatter(p_ok, N_imp, 42, turb_ok, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
cb_s1 = colorbar; cb_s1.Label.String = 'Wind Turbulence \sigma_{turb} [m/s]';
xlabel('Launch Pitch Angle \theta_0 [deg]', 'FontWeight', 'bold');
ylabel('True Downrange Impact North [m]', 'FontWeight', 'bold');
title('Downrange Sensitivity to Launch Pitch & Turbulence', 'FontWeight', 'bold');

nexttile; hold on; grid on;
scatter(wE_ok, E_imp, 42, turb_ok, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
cb_s2 = colorbar; cb_s2.Label.String = 'Wind Turbulence \sigma_{turb} [m/s]';
xlabel('Mean East Crosswind W_E [m/s]', 'FontWeight', 'bold');
ylabel('True Crossrange Impact East [m]', 'FontWeight', 'bold');
title('Crossrange Sensitivity to Crosswind & Turbulence', 'FontWeight', 'bold');

sgtitle(sprintf('Parametric Impact Sensitivity (%d Valid Runs)', N_ok), 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(fig2, 'MC100_Sensitivity_Analysis.png', 'Resolution', 250);
fprintf('Saved MC100_Dispersion_Spread.png and MC100_Sensitivity_Analysis.png.\n');

%% =========================================================================
%  LOCAL HELPERS (2D COVARIANCE ELLIPSE & TOOLBOX-FREE PERCENTILE)
%% =========================================================================
function [ex, ey] = cov_ellipse_2d(x, y, chi2_val)
    mu = [mean(x); mean(y)];
    C  = cov(x, y);
    [V, D] = eig(C);
    D = max(real(D), 0);
    t = linspace(0, 2*pi, 360);
    pts = mu + real(V) * sqrt(chi2_val * D) * [cos(t); sin(t)];
    ex = pts(1, :);
    ey = pts(2, :);
end

function val = prctile_local(v, p)
    % Toolbox-free percentile (does not require Statistics Toolbox)
    vs = sort(v(isfinite(v)));
    n  = numel(vs);
    idx = (p / 100) * (n - 1) + 1;
    lo  = max(1, floor(idx));
    hi  = min(n, ceil(idx));
    val = vs(lo) + (idx - lo) * (vs(hi) - vs(lo));
end