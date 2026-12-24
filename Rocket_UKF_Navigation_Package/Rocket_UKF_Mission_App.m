function Rocket_UKF_Mission_App()
%ROCKET_UKF_MISSION_APP  Interactive MATLAB App for Sounding Rocket UKF Target Analysis
%
%   Launches a maximized standalone MATLAB GUI that runs your Sounding Rocket
%   6-DOF + 16-State ES-UKF simulation and displays ONE unified Impact Target
%   Accuracy plot containing:
%     - True Impact Point (Target dot at 0,0)
%     - Pure IMU Only Miss Circle & Landing Point (uncalibrated baseline)
%     - UKF (GPS Cal -> IMU Coast) Miss Circle & Landing Point
%     - UKF 3-Sigma Confidence Circle (added directly to the primary plot)
%
%   Mission Inputs:
%     - Launch Angle (Pitch) [deg]
%     - Launch Height (Altitude) [m]
%     - Ground Calibration on Launch Pad (10 s GPS + IMU) [ON/OFF]
%     - GPS Cutoff Trigger:
%         * Range from Target [m]  (GPS+IMU until X m from target, then IMU-only)
%         * Time After Launch [s]  (GPS+IMU for T s after liftoff, then IMU-only)
%         * Range from Launch [m]  (GPS+IMU for X m downrange, then IMU-only)
%         * Always ON (No Cutoff)  (Full-flight GPS+IMU reference)
%
%   Usage:
%     >> Rocket_UKF_Mission_App

    % Verify required physics files are on path
    if exist('rocketFlightDynamics', 'file') ~= 2 || exist('rocketAeroTables', 'file') ~= 2
        errordlg(['Please set MATLAB''s Current Folder to the extracted folder containing ' ...
                  'Rocket_UKF_Mission_App.m, run_rocket_ukf_sim.m, rocketFlightDynamics.m, ' ...
                  'and rocketAeroTables.m.'], 'Missing Rocket Files');
        return;
    end

    % Shared state between callbacks (caches 6-DOF flight for instant GPS-cutoff sweeps!)
    appData = struct();
    appData.flight_cache = [];
    appData.last_res     = [];

    % --- Create Main App Window (Maximized by Default) ---
    fig = uifigure('Name', 'Sounding Rocket UKF — GPS-Denied Target Accuracy App', ...
                   'Position', [60, 60, 1400, 780], ...
                   'Color', [0.96, 0.97, 0.98]);
    try
        fig.WindowState = 'maximized';
    catch
        scr = get(0, 'ScreenSize');
        fig.Position = [1, 40, scr(3), scr(4) - 80];
    end

    mainGrid = uigridlayout(fig, [1, 2]);
    mainGrid.ColumnWidth   = {355, '1x'};
    mainGrid.RowHeight     = {'1x'};
    mainGrid.Padding       = [10, 10, 10, 10];
    mainGrid.ColumnSpacing = 12;

    % =====================================================================
    % LEFT PANEL: MISSION INPUTS & TELEMETRY READOUT
    % =====================================================================
    ctrlPanel = uipanel(mainGrid, 'Title', 'Mission & Navigation Inputs', ...
                        'FontWeight', 'bold', 'FontSize', 12, ...
                        'BackgroundColor', [1, 1, 1]);
    ctrlGrid = uigridlayout(ctrlPanel, [16, 2]);
    ctrlGrid.ColumnWidth   = {'1.15x', '0.85x'};
    ctrlGrid.RowHeight     = {24, 26, 26, 8, 24, 24, 26, 26, 8, 26, 8, 38, 28, 22, 20, '1x'};
    ctrlGrid.Padding       = [12, 10, 12, 10];
    ctrlGrid.RowSpacing    = 5;

    % Section 1: Launch Conditions
    lblSec1 = uilabel(ctrlGrid, 'Text', '1. Launch Conditions', ...
                      'FontWeight', 'bold', 'FontColor', [0.10, 0.30, 0.58]);
    lblSec1.Layout.Row = 1; lblSec1.Layout.Column = [1, 2];

    lblPitch = uilabel(ctrlGrid, 'Text', 'Launch Angle (Pitch) [deg]:');
    lblPitch.Layout.Row = 2; lblPitch.Layout.Column = 1;
    edtPitch = uieditfield(ctrlGrid, 'numeric', 'Value', 30, 'Limits', [5, 85], ...
                           'ValueDisplayFormat', '%.1f');
    edtPitch.Layout.Row = 2; edtPitch.Layout.Column = 2;

    lblAlt = uilabel(ctrlGrid, 'Text', 'Launch Height (Alt) [m]:');
    lblAlt.Layout.Row = 3; lblAlt.Layout.Column = 1;
    edtAlt = uieditfield(ctrlGrid, 'numeric', 'Value', 3, 'Limits', [0, 10000], ...
                         'ValueDisplayFormat', '%.1f');
    edtAlt.Layout.Row = 3; edtAlt.Layout.Column = 2;

    % Section 2: GPS + IMU Calibration & GPS Cutoff
    lblSec2 = uilabel(ctrlGrid, 'Text', '2. GPS + IMU Calibration & Cutoff', ...
                      'FontWeight', 'bold', 'FontColor', [0.10, 0.30, 0.58]);
    lblSec2.Layout.Row = 5; lblSec2.Layout.Column = [1, 2];

    chkGroundCal = uicheckbox(ctrlGrid, ...
                              'Text', 'Ground Calibration (10 s Pad GPS+IMU)', ...
                              'Value', true);
    chkGroundCal.Layout.Row = 6; chkGroundCal.Layout.Column = [1, 2];

    lblMode = uilabel(ctrlGrid, 'Text', 'GPS Cutoff Trigger:');
    lblMode.Layout.Row = 7; lblMode.Layout.Column = 1;
    ddMode = uidropdown(ctrlGrid, ...
                        'Items', {'Range from Target [m]', ...
                                  'Time After Launch [s]', ...
                                  'Range from Launch [m]', ...
                                  'Always ON (No Cutoff)'}, ...
                        'Value', 'Time After Launch [s]');
    ddMode.Layout.Row = 7; ddMode.Layout.Column = 2;

    lblCutVal = uilabel(ctrlGrid, 'Text', 'GPS ON Time After Launch [s]:');
    lblCutVal.Layout.Row = 8; lblCutVal.Layout.Column = 1;
    edtCutVal = uieditfield(ctrlGrid, 'numeric', 'Value', 10, 'Limits', [0, 200], ...
                            'ValueDisplayFormat', '%.1f');
    edtCutVal.Layout.Row = 8; edtCutVal.Layout.Column = 2;

    % Display Scale Control (re-scales the single plot immediately)
    lblScale = uilabel(ctrlGrid, 'Text', 'Plot View Scale:');
    lblScale.Layout.Row = 10; lblScale.Layout.Column = 1;
    ddScale = uidropdown(ctrlGrid, ...
                         'Items', {'Fit All (IMU + UKF + 3σ)', ...
                                   'Fit Pure IMU & UKF', ...
                                   'Zoom to UKF + 3σ', ...
                                   'Zoom to UKF Miss Circle'}, ...
                         'Value', 'Fit All (IMU + UKF + 3σ)');
    ddScale.Layout.Row = 10; ddScale.Layout.Column = 2;

    % Run Buttons
    btnRun = uibutton(ctrlGrid, 'push', 'Text', 'RUN SIMULATION & PLOT', ...
                      'FontWeight', 'bold', 'FontSize', 12, ...
                      'BackgroundColor', [0.10, 0.45, 0.80], ...
                      'FontColor', [1, 1, 1]);
    btnRun.Layout.Row = 12; btnRun.Layout.Column = [1, 2];

    btnForceFull = uibutton(ctrlGrid, 'push', 'Text', 'Force Full 6-DOF Re-Run (New Sensor Noise)', ...
                            'FontSize', 10, ...
                            'BackgroundColor', [0.92, 0.94, 0.96]);
    btnForceFull.Layout.Row = 13; btnForceFull.Layout.Column = [1, 2];

    % Live Status Indicator
    lblStatus = uilabel(ctrlGrid, 'Text', 'Status: Ready — click RUN SIMULATION', ...
                        'FontWeight', 'bold', 'FontColor', [0.15, 0.50, 0.20]);
    lblStatus.Layout.Row = 14; lblStatus.Layout.Column = [1, 2];

    lblSummaryHdr = uilabel(ctrlGrid, 'Text', 'Mission & Impact Results:', ...
                            'FontWeight', 'bold', 'FontColor', [0.20, 0.20, 0.25]);
    lblSummaryHdr.Layout.Row = 15; lblSummaryHdr.Layout.Column = [1, 2];

    txtSummary = uitextarea(ctrlGrid, 'Editable', 'off', ...
                            'FontName', 'Monospaced', 'FontSize', 9.5, ...
                            'Value', {'Set Launch Angle, Launch Height, and GPS Cutoff,', ...
                                      'then click RUN SIMULATION.', ...
                                      '', ...
                                      'Mission Flow:', ...
                                      '  1. Ground Calibration (Pad GPS+IMU)', ...
                                      '  2. In-Flight Calibration (GPS+IMU)', ...
                                      '  3. GPS Cutoff -> Pure-IMU Coast to Impact', ...
                                      '', ...
                                      'Single Unified Plot shows:', ...
                                      '  - True Impact Target Dot (0, 0)', ...
                                      '  - Pure IMU Only Miss Circle', ...
                                      '  - UKF (GPS->IMU) Miss Circle', ...
                                      '  - UKF 3-Sigma Confidence Circle'});
    txtSummary.Layout.Row = 16; txtSummary.Layout.Column = [1, 2];

    % =====================================================================
    % RIGHT PANEL: ONE UNIFIED IMPACT TARGET ACCURACY PLOT
    % =====================================================================
    plotPanel = uipanel(mainGrid, 'Title', 'Impact Point Target Accuracy (Unified Plot with 3-Sigma)', ...
                        'FontWeight', 'bold', 'FontSize', 12, ...
                        'BackgroundColor', [1, 1, 1]);
    plotGrid = uigridlayout(plotPanel, [3, 1]);
    plotGrid.RowHeight  = {28, 22, '1x'};
    plotGrid.ColumnWidth = {'1x'};
    plotGrid.Padding    = [14, 10, 14, 12];
    plotGrid.RowSpacing = 4;

    lblMainTitle = uilabel(plotGrid, ...
                           'Text', 'Impact Point Target Accuracy — Ready to Run', ...
                           'HorizontalAlignment', 'center', ...
                           'FontWeight', 'bold', 'FontSize', 15, ...
                           'FontColor', [0.08, 0.12, 0.20]);
    lblMainTitle.Layout.Row = 1; lblMainTitle.Layout.Column = 1;

    lblPhaseBanner = uilabel(plotGrid, ...
                             'Text', 'Phases: Ground Calibration (GPS+IMU) -> In-Flight Calibration (GPS+IMU) -> GPS Cutoff -> IMU-Only Coast', ...
                             'HorizontalAlignment', 'center', ...
                             'FontSize', 11, 'FontColor', [0.30, 0.35, 0.42]);
    lblPhaseBanner.Layout.Row = 2; lblPhaseBanner.Layout.Column = 1;

    axMain = uiaxes(plotGrid);
    axMain.Layout.Row = 3; axMain.Layout.Column = 1;
    title(axMain, 'Target Impact Circles: Pure IMU vs UKF (GPS+IMU -> IMU) & 3\sigma Bound');
    xlabel(axMain, 'Cross-Range Error \DeltaEast [m]');
    ylabel(axMain, 'Down-Range Error \DeltaNorth [m]');
    grid(axMain, 'on');

    % --- Wire Callbacks ---
    ddMode.ValueChangedFcn       = @onModeChanged;
    ddScale.ValueChangedFcn      = @onScaleChanged;
    btnRun.ButtonPushedFcn       = @(~,~) executeRun(false);
    btnForceFull.ButtonPushedFcn = @(~,~) executeRun(true);

    % ---------------------------------------------------------------------
    % CALLBACK: Update Cutoff Label & Sensible Default on Mode Change
    % ---------------------------------------------------------------------
    function onModeChanged(src, ~)
        switch src.Value
            case 'Range from Target [m]'
                lblCutVal.Text   = 'Cutoff Range from Target [m]:';
                edtCutVal.Enable = 'on';
                edtCutVal.Limits = [0, 50000];
                edtCutVal.Value  = 3000;
            case 'Time After Launch [s]'
                lblCutVal.Text   = 'GPS ON Time After Launch [s]:';
                edtCutVal.Enable = 'on';
                edtCutVal.Limits = [0, 200];
                edtCutVal.Value  = 10;
            case 'Range from Launch [m]'
                lblCutVal.Text   = 'GPS ON Range from Launch [m]:';
                edtCutVal.Enable = 'on';
                edtCutVal.Limits = [0, 50000];
                edtCutVal.Value  = 4000;
            case 'Always ON (No Cutoff)'
                lblCutVal.Text   = 'GPS Cutoff Value: (Disabled)';
                edtCutVal.Enable = 'off';
        end
    end

    % ---------------------------------------------------------------------
    % CALLBACK: Instant Re-Zoom When Changing Plot View Scale
    % ---------------------------------------------------------------------
    function onScaleChanged(~, ~)
        if ~isempty(appData.last_res)
            plotUnifiedCircle(appData.last_res);
        end
    end

    % ---------------------------------------------------------------------
    % CALLBACK: Run Simulation & Update the Unified Impact Plot
    % ---------------------------------------------------------------------
    function executeRun(forceFull)
        btnRun.Enable       = 'off';
        btnForceFull.Enable = 'off';
        lblStatus.FontColor = [0.75, 0.40, 0.05];
        lblStatus.Text      = 'Status: Starting simulation...';
        drawnow;

        try
            cfg = struct();
            cfg.Pitch_launch_deg  = edtPitch.Value;
            cfg.Alt_launch_m      = edtAlt.Value;
            cfg.enable_ground_cal = chkGroundCal.Value;
            cfg.gps_cutoff_mode   = ddMode.Value;
            cfg.gps_cutoff_value  = edtCutVal.Value;

            if forceFull
                appData.flight_cache = [];
            end

            [res, fc_out] = run_rocket_ukf_sim(cfg, appData.flight_cache, @updateStatus);
            appData.flight_cache = fc_out;
            appData.last_res     = res;

            plotUnifiedCircle(res);
            updateSummaryText(res);

            if res.used_cache
                lblStatus.Text = sprintf('Status: Done in %.2f s (fast cached 6-DOF)', res.elapsed_s);
            else
                lblStatus.Text = sprintf('Status: Done in %.2f s (full 6-DOF + UKF)', res.elapsed_s);
            end
            lblStatus.FontColor = [0.12, 0.52, 0.20];

        catch ME
            lblStatus.Text      = 'Status: Error occurred';
            lblStatus.FontColor = [0.78, 0.12, 0.12];
            uialert(fig, sprintf('%s\n(Line %d in %s)', ME.message, ME.stack(1).line, ME.stack(1).name), ...
                    'Simulation Error');
        end

        btnRun.Enable       = 'on';
        btnForceFull.Enable = 'on';
        drawnow;
    end

    function updateStatus(msg)
        lblStatus.Text = ['Status: ', msg];
        drawnow;
    end

    % ---------------------------------------------------------------------
    % PLOTTER: ONE Single Unified Primary Circle Plot (IMU + UKF + 3-Sigma)
    % ---------------------------------------------------------------------
    function plotUnifiedCircle(r)
        th_circ = linspace(0, 2*pi, 360);

        % --- Update Header Titles ---
        lblMainTitle.Text = sprintf( ...
            'Impact Point Target Accuracy (Pitch = %.1f deg | Launch Alt = %.1f m | True Downrange = %.1f m)', ...
            r.Pitch_launch_deg, r.Alt_launch_m, r.true_downrange_m);

        if r.cfg.enable_ground_cal
            gcal_str = sprintf('%.0f s Ground Cal (GPS+IMU)', r.T_IGNITION);
        else
            gcal_str = 'No Ground Cal';
        end

        if r.gps_was_cut
            lblPhaseBanner.Text = sprintf( ...
                'Phases: %s  ->  %.1f s In-Flight Cal (GPS+IMU)  ->  GPS CUT OFF (%.0f m from target)  ->  %.1f s IMU-Only Coast', ...
                gcal_str, r.t_inflight_cal, r.range_to_target_at_cutoff, r.t_imu_coast);
            ukf_label = 'UKF (GPS Cal -> IMU Coast)';
        else
            lblPhaseBanner.Text = sprintf( ...
                'Phases: %s  ->  %.1f s Full-Flight GPS+IMU Fusion (No GPS Cutoff)', ...
                gcal_str, r.t_flight_total);
            ukf_label = 'UKF (GPS + IMU Full Flight)';
        end

        % Force-clear ALL previous graphics objects cleanly
        delete(allchild(axMain));
        cla(axMain, 'reset');
        hold(axMain, 'on');
        grid(axMain, 'on');
        axis(axMain, 'equal');

        % Select plot radius limit based on View Scale dropdown
        switch ddScale.Value
            case 'Fit All (IMU + UKF + 3σ)'
                lim_view = max([r.R_imp_imu, r.R_imp_ukf, r.R_ukf_3sig_h, 10]) * 1.15;
            case 'Fit Pure IMU & UKF'
                lim_view = max([r.R_imp_imu, r.R_imp_ukf, 10]) * 1.18;
            case 'Zoom to UKF + 3σ'
                lim_view = max([r.R_imp_ukf * 1.5, r.R_ukf_3sig_h * 1.18, 5.0]);
            case 'Zoom to UKF Miss Circle'
                lim_view = max([r.R_imp_ukf * 1.8, 3.0]);
        end

        % Crosshairs at (0,0) spanning the full axes
        lim_cross = max([lim_view, r.R_imp_imu, r.R_ukf_3sig_h]) * 1.25;
        plot(axMain, [-lim_cross, lim_cross], [0, 0], 'k:');
        plot(axMain, [0, 0], [-lim_cross, lim_cross], 'k:');

        % Draw circles from largest to smallest so fills layer cleanly without hiding smaller circles
        % 1. UKF 3-Sigma Confidence Circle (Green Dashed)
        hSig3 = fill(axMain, r.R_ukf_3sig_h * cos(th_circ), r.R_ukf_3sig_h * sin(th_circ), [0.20, 0.72, 0.35], ...
                     'FaceAlpha', 0.12, 'EdgeColor', [0.12, 0.55, 0.22], 'LineStyle', '--', 'LineWidth', 1.8, ...
                     'DisplayName', sprintf('UKF 3\\sigma Confidence Circle (R = %.2f m)', r.R_ukf_3sig_h));

        % 2. Pure IMU Only Circle (Orange Dashed)
        hIMU = fill(axMain, r.R_imp_imu * cos(th_circ), r.R_imp_imu * sin(th_circ), [0.95, 0.70, 0.45], ...
                    'FaceAlpha', 0.16, 'EdgeColor', [0.85, 0.35, 0.05], 'LineStyle', '--', 'LineWidth', 1.8, ...
                    'DisplayName', sprintf('Pure IMU Only Circle (R = %.1f m)', r.R_imp_imu));

        % 3. UKF (GPS Cal -> IMU Coast) Actual Miss Circle (Red Solid)
        hUKF = fill(axMain, r.R_imp_ukf * cos(th_circ), r.R_imp_ukf * sin(th_circ), [0.90, 0.20, 0.20], ...
                    'FaceAlpha', 0.14, 'EdgeColor', [0.85, 0.10, 0.10], 'LineStyle', '-', 'LineWidth', 2.2, ...
                    'DisplayName', sprintf('%s Circle (R = %.2f m)', ukf_label, r.R_imp_ukf));

        % Ensure smaller circle stays visually on top of larger fill
        if r.R_ukf_3sig_h < r.R_imp_imu
            uistack(hSig3, 'top');
        end
        uistack(hUKF, 'top');

        % Radial miss vectors from (0,0) to current landing points ONLY
        plot(axMain, [0, r.dE_imp_imu], [0, r.dN_imp_imu], ':', 'Color', [0.50, 0.22, 0.0], 'LineWidth', 1.5);
        plot(axMain, [0, r.dE_imp_ukf], [0, r.dN_imp_ukf], 'r:', 'LineWidth', 1.6);

        % Impact Markers
        hTrue = scatter(axMain, 0, 0, 120, 'b', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, ...
                        'DisplayName', 'True Impact Point (Target)');
        hPtIMU = scatter(axMain, r.dE_imp_imu, r.dN_imp_imu, 100, [0.90, 0.40, 0.05], '^', 'filled', ...
                         'MarkerEdgeColor', 'k', 'DisplayName', 'Pure IMU Landing Point');
        hPtUKF = scatter(axMain, r.dE_imp_ukf, r.dN_imp_ukf, 95, 'r', 'd', 'filled', ...
                         'MarkerEdgeColor', 'k', 'DisplayName', [ukf_label, ' Landing Point']);

        legHandles = [hIMU, hUKF, hSig3, hTrue, hPtIMU, hPtUKF];
        if ~r.gps_was_cut
            hPtGPS = scatter(axMain, r.dE_imp_gps, r.dN_imp_gps, 75, [0.15, 0.55, 0.85], 's', 'filled', ...
                             'MarkerEdgeColor', 'k', ...
                             'DisplayName', sprintf('Raw GPS Fix at Impact (%.2f m)', r.R_imp_gps));
            legHandles = [legHandles, hPtGPS]; %#ok<AGROW>
        end

        xlim(axMain, [-lim_view, lim_view]);
        ylim(axMain, [-lim_view, lim_view]);
        xlabel(axMain, 'Cross-Range Error \DeltaEast [m]', 'FontWeight', 'bold');
        ylabel(axMain, 'Down-Range Error \DeltaNorth [m]', 'FontWeight', 'bold');
        title(axMain, sprintf('Pure IMU: %.1f m  |  UKF Miss: %.2f m (%.1f%% Reduction)  |  UKF 3\\sigma: %.2f m', ...
                              r.R_imp_imu, r.R_imp_ukf, r.pct_reduction, r.R_ukf_3sig_h), ...
              'FontSize', 12);
        legend(axMain, legHandles, 'Location', 'eastoutside', 'FontSize', 10);
        hold(axMain, 'off');
    end

    % ---------------------------------------------------------------------
    % SUMMARY TEXT FORMATTER
    % ---------------------------------------------------------------------
    function updateSummaryText(r)
        if r.gps_was_cut
            cut_lines = { ...
                sprintf('GPS Cut Off @ t  : %.2f s (%.2f s post-launch)', r.t_cutoff, r.t_inflight_cal), ...
                sprintf('Range to Target  : %.1f m at GPS cutoff', r.range_to_target_at_cutoff), ...
                sprintf('Range from Pad   : %.1f m at GPS cutoff', r.range_from_launch_at_cutoff), ...
                sprintf('IMU-Only Coast   : %.2f s to impact', r.t_imu_coast) };
        else
            cut_lines = { ...
                'GPS Cutoff       : None (GPS ON to impact)', ...
                sprintf('In-Flight GPS    : %.2f s (full flight)', r.t_flight_total) };
        end

        if r.cfg.enable_ground_cal
            pad_str = sprintf('ON  (%.0f s, %d fixes)', r.T_IGNITION, r.gps_fixes_pad);
        else
            pad_str = 'OFF (0 fixes)';
        end

        lines = [ ...
            { '=== TRAJECTORY ===', ...
              sprintf('Launch Angle     : %.1f deg', r.Pitch_launch_deg), ...
              sprintf('Launch Height    : %.1f m', r.Alt_launch_m), ...
              sprintf('Apogee Altitude  : %.1f m', r.apogee_m), ...
              sprintf('True Downrange   : %.1f m', r.true_downrange_m), ...
              sprintf('Flight Duration  : %.2f s', r.t_flight_total), ...
              '', ...
              '=== CALIBRATION & GPS CUTOFF ===', ...
              sprintf('Ground Cal (Pad) : %s', pad_str), ...
              sprintf('In-Flight Fixes  : %d GPS updates', r.gps_fixes_flight) }, ...
            cut_lines, ...
            { '', ...
              '=== TARGET MISS CIRCLES ===', ...
              sprintf('Pure IMU Only    : R = %7.2f m', r.R_imp_imu), ...
              sprintf('  (dE=%+.1f m, dN=%+.1f m)', r.dE_imp_imu, r.dN_imp_imu), ...
              sprintf('UKF (GPS->IMU)   : R = %7.2f m', r.R_imp_ukf), ...
              sprintf('  (dE=%+.2f m, dN=%+.2f m)', r.dE_imp_ukf, r.dN_imp_ukf), ...
              sprintf('UKF 3-Sigma Rad  : R = %7.2f m', r.R_ukf_3sig_h), ...
              sprintf('Error Reduction  : %.2f %% vs Pure IMU', r.pct_reduction), ...
              '', ...
              '=== ACCEL BIAS AT CUTOFF [m/s^2] ===', ...
              sprintf('Est : [%+.3f, %+.3f, %+.3f]', r.ba_at_cutoff(1), r.ba_at_cutoff(2), r.ba_at_cutoff(3)), ...
              sprintf('True: [%+.3f, %+.3f, %+.3f]', r.ba_true_mean(1), r.ba_true_mean(2), r.ba_true_mean(3)) } ];

        txtSummary.Value = lines;
    end
end
