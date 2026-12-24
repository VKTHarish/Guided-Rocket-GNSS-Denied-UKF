function [res, flight_cache] = run_rocket_ukf_sim(cfg, flight_cache, progressFcn)
%RUN_ROCKET_UKF_SIM  Sounding Rocket 6-DOF + 16-State ES-UKF Engine (App Backend)
%
%   [res, flight_cache] = run_rocket_ukf_sim(cfg, flight_cache, progressFcn)
%
%   Runs your exact Cruciform Wraparound-Fin Sounding Rocket 6-DOF flight
%   dynamics (rocketFlightDynamics.m + rocketAeroTables.m) and sensor suite
%   (STIM210 Gyro, MPU-9250 Accel, 2 Hz GPS), then executes the 16-state
%   Error-State UKF with 3-phase GPS-denied mission logic:
%     Phase 1: Ground Calibration on launch pad (0..10 s, GPS + IMU ON)
%     Phase 2: In-Flight Calibration after ignition (GPS + IMU ON)
%     Phase 3: GPS Cutoff -> IMU-Only Coast to Impact (using calibrated biases)
%
%   Inputs:
%     cfg.Pitch_launch_deg   : Launch elevation angle [deg] (default 30)
%     cfg.Alt_launch_m       : Launch pad altitude [m] (default 3)
%     cfg.enable_ground_cal  : Logical, enable 10 s pad GPS+IMU calibration (default true)
%     cfg.gps_cutoff_mode    : 'Range from Target [m]' | 'Time After Launch [s]' |
%                              'Range from Launch [m]' | 'Always ON (No Cutoff)'
%     cfg.gps_cutoff_value   : Cutoff threshold matching mode
%     flight_cache           : Optional struct from previous run; reused if
%                              Pitch_launch_deg & Alt_launch_m are unchanged.
%     progressFcn            : Optional @(msg) callback for GUI status updates.

    if nargin < 1 || isempty(cfg), cfg = struct(); end
    if nargin < 2, flight_cache = []; end
    if nargin < 3 || isempty(progressFcn), progressFcn = @(msg) []; end

    % Defaults (100% backward compatible with Rocket_UKF_Mission_App)
    if ~isfield(cfg, 'Pitch_launch_deg'),    cfg.Pitch_launch_deg    = 30; end
    if ~isfield(cfg, 'Alt_launch_m'),        cfg.Alt_launch_m        = 3;  end
    if ~isfield(cfg, 'enable_ground_cal'),   cfg.enable_ground_cal   = true; end
    if ~isfield(cfg, 'gps_cutoff_mode'),     cfg.gps_cutoff_mode     = 'Range from Target [m]'; end
    if ~isfield(cfg, 'gps_cutoff_value'),    cfg.gps_cutoff_value    = 3000; end
    if ~isfield(cfg, 'wind_ned_mean'),       cfg.wind_ned_mean       = [0; 0; 0]; end
    if ~isfield(cfg, 'wind_turb_sigma'),     cfg.wind_turb_sigma     = [0; 0; 0]; end
    if ~isfield(cfg, 'wind_turb_tau'),       cfg.wind_turb_tau       = 2.0; end
    if ~isfield(cfg, 'enforce_alpha_limit'), cfg.enforce_alpha_limit = true; end
    if ~isfield(cfg, 'rng_seed'),            cfg.rng_seed            = []; end
    if ~isfield(cfg, 'verbose'),             cfg.verbose             = true; end

    cfg.wind_ned_mean = cfg.wind_ned_mean(:);
    if isscalar(cfg.wind_turb_sigma)
        cfg.wind_turb_sigma = [cfg.wind_turb_sigma; cfg.wind_turb_sigma; 0.5*cfg.wind_turb_sigma];
    else
        cfg.wind_turb_sigma = cfg.wind_turb_sigma(:);
    end

    if ~isempty(cfg.rng_seed)
        rng(cfg.rng_seed, 'twister');
    end

    t_wall_start = tic;

    % Check if cached 6-DOF + sensor flight can be reused
    has_wind = any(abs(cfg.wind_ned_mean) > 1e-12) || any(abs(cfg.wind_turb_sigma) > 1e-12);
    need_flight = isempty(flight_cache) || ...
                  ~isstruct(flight_cache) || ...
                  has_wind || ...
                  abs(flight_cache.Pitch_launch_deg - cfg.Pitch_launch_deg) > 1e-9 || ...
                  abs(flight_cache.Alt_launch_m     - cfg.Alt_launch_m)     > 1e-9;

    used_cache = ~need_flight;

    if need_flight
        progressFcn('Running 6-DOF Rocket Dynamics & Sensor Models...');
        flight_cache = simulate_6dof_and_sensors(cfg, progressFcn);
    else
        progressFcn('Reusing cached 6-DOF flight telemetry (fast UKF pass)...');
    end

    progressFcn('Running 16-State ES-UKF (Ground Cal -> In-Flight Cal -> GPS Cutoff -> IMU Coast)...');
    res = run_ukf_on_flight(flight_cache, cfg);
    res.used_cache   = used_cache;
    res.elapsed_s    = toc(t_wall_start);
    progressFcn(sprintf('Done in %.2f s', res.elapsed_s));
end

%% =========================================================================
%  PART 1: EXACT 6-DOF ROCKET DYNAMICS & SENSOR TELEMETRY GENERATOR
%          (Exact rocket geometry, mass/CG/inertia, aero, motor & sensors)
%% =========================================================================
function fc = simulate_6dof_and_sensors(cfg, progressFcn)
    Pitch_launch_deg    = cfg.Pitch_launch_deg;
    Alt_launch_m        = cfg.Alt_launch_m;
    wind_ned_mean       = cfg.wind_ned_mean(:);
    wind_turb_sigma     = cfg.wind_turb_sigma(:);
    wind_turb_tau       = cfg.wind_turb_tau;
    enforce_alpha_limit = cfg.enforce_alpha_limit;
    verbose_mode        = cfg.verbose;

    % --- Rocket Geometry (UNCHANGED) ---
    bodyRadius = 0.04; % m
    Dr         = 2 * bodyRadius; % m

    % --- Mass & CG (UNCHANGED) ---
    mass_fuse              = 0.21783;
    mass_warhead_body      = 1.00192;
    mass_warhead           = 2.95941;
    mass_head_end          = 0.65477;
    mass_rocket_motor      = 0.79223;
    mass_lock_pin_20mm     = 0.12888;
    mass_M4_12_screw_20num = 0.02521;
    mass_nozzle_body       = 2.27357;
    mass_fins              = 0.34994;
    mass_torsion_rod       = 0.02255;
    mass_spring            = 0.02238;
    mass_nozzle_liner      = 0.13830;
    mass_propellant        = 3.10253;

    Mr_f = mass_fuse + mass_warhead_body + mass_warhead + mass_head_end + ...
           mass_rocket_motor + mass_lock_pin_20mm + mass_M4_12_screw_20num + ...
           mass_nozzle_body + mass_fins + mass_torsion_rod + mass_spring + ...
           mass_nozzle_liner + mass_propellant;
    Mr_e = Mr_f - mass_propellant;

    fuse_x = -0.09259;  warhead_body_x = -0.36728;  warhead_x = -0.36391;
    head_end_x = -0.63389;  rocket_motor_x = -0.94433;  lock_pin_20mm_x = -0.94433;
    M4_12_screw_20num_x = -0.94433;  nozzle_body_x = -1.29664;  fins_x = -1.33835;
    torsion_rod_x = -1.33095;  spring_x = -1.33733;  nozzle_liner_x = -1.27033;
    propellant_x = -0.94433;

    cg_x = (mass_fuse*fuse_x + mass_warhead_body*warhead_body_x + mass_warhead*warhead_x + ...
            mass_head_end*head_end_x + mass_rocket_motor*rocket_motor_x + ...
            mass_lock_pin_20mm*lock_pin_20mm_x + mass_M4_12_screw_20num*M4_12_screw_20num_x + ...
            mass_nozzle_body*nozzle_body_x + mass_fins*fins_x + mass_torsion_rod*torsion_rod_x + ...
            mass_spring*spring_x + mass_nozzle_liner*nozzle_liner_x + mass_propellant*propellant_x) / Mr_f;
    cg_y = 0; cg_z = 0;

    cg_x_e = (mass_fuse*fuse_x + mass_warhead_body*warhead_body_x + mass_warhead*warhead_x + ...
              mass_head_end*head_end_x + mass_rocket_motor*rocket_motor_x + ...
              mass_lock_pin_20mm*lock_pin_20mm_x + mass_M4_12_screw_20num*M4_12_screw_20num_x + ...
              mass_nozzle_body*nozzle_body_x + mass_fins*fins_x + mass_torsion_rod*torsion_rod_x + ...
              mass_spring*spring_x + mass_nozzle_liner*nozzle_liner_x) / Mr_e;
    cg_y_e = 0; cg_z_e = 0;

    [Ixx_f, Ixx_e, Iyy_f, Iyy_e, Izz_f, Izz_e] = rocket_inertia_buildup(verbose_mode);

    % --- Sensor Parameters (UNCHANGED) ---
    update_rate_onboard_gps = 500; % ms (2 Hz)
    [beta_initial, sigma_u, bias_instability, update_rate_onboard_gyro_8ms] = gyro_init_param();

    update_rate_onboard_acc_8ms = 8;
    acc_noise_density     = 100;             % [ug/sqrt(Hz)]
    acc_init_bias         = [50; -30; 80];   % [mg]
    acc_bias_instability  = 10;              % [mg]
    acc_gm_tau            = 100;             % [s]
    acc_scale_ppm         = [500; 500; 500]; % [ppm]
    acc_misalignment_mrad = 1;               % [mrad]
    acc_nonlinear_coeff   = [0; 0; 0];
    acc_temp_coeff        = [50e-6; 50e-6; 50e-6];
    acc_temp_ref          = 25;
    acc_g_dep_coeff       = [0; 0; 0];
    acc_quantization_lsb  = 0.00025;
    acc_bandwidth_hz      = 50;
    acc_T_C               = 25;

    v_Accel_SF_mps2_prev           = [0; 0; 0];
    v_BetaStochastic_Accel_mg_prev = [0; 0; 0];

    update_rate_onboard_OBC = 0.004; % s (250 Hz)
    AERO_DAMPING_ON         = false;
    S_ref_aero              = 0.25 * pi * Dr^2;
    ALPHA_LIMIT_DEG         = 9;
    V_MIN_ALPHA             = 30;
    stop_reason             = '';
    PAD_HOLD_SEGMENTS       = 100; % 10.0 s pad hold

    % --- Mission & Motor Sizing (UNCHANGED) ---
    Mission_start_time     = 0;
    T_MOTOR                = 8370;    % [N]
    ve_mag                 = 2157.5;  % [m/s]
    T_IGNITION             = 10.0;    % [s]
    T_BURNOUT              = T_IGNITION + 0.8; % [s]
    simulation_update_rate = 0.004;   % [s]
    dynamic_update_rate    = 0.1;     % [s]
    nSub                   = round(dynamic_update_rate / simulation_update_rate);

    % Ensure stop time easily covers impact even for steep launch angles or high launch altitudes
    [~, ~, ~, t_imp_ref, ~, ~] = predict_trajectory(Mr_f, Mr_e, T_MOTOR, ve_mag, T_BURNOUT - T_IGNITION, Pitch_launch_deg, Dr, Alt_launch_m);
    Mission_stop_time = max(120, ceil(T_IGNITION + t_imp_ref + 35));
    Dynamic_time_line = Mission_start_time:dynamic_update_rate:Mission_stop_time;

    % --- Date / Epoch for GPS Constellation (UNCHANGED) ---
    s_Year0 = 2024; s_Month0 = 12; s_Day0 = 1;
    s_Hours0 = 9;   s_Minutes0 = 50; s_Seconds0 = 10;

    % --- Aerodynamics Tables ---
    [~, AERO] = rocketAeroTables();
    MATLAB_STATE = [];
    ukf_params   = ukf_getNavParams();

    % Launch Pad Coordinates (UNCHANGED)
    Lat_pad_deg = 13.742378;
    Lon_pad_deg = 80.209822;

    % Preallocate telemetry buffers
    maxK = ceil((Mission_stop_time - Mission_start_time) / simulation_update_rate) + 500;
    t_log        = nan(1, maxK);
    f_meas_log   = nan(3, maxK);
    w_meas_log   = nan(3, maxK);
    gps_lla_log  = nan(3, maxK);
    gps_new_log  = false(1, maxK);
    true_lat_log = nan(1, maxK);
    true_lon_log = nan(1, maxK);
    true_alt_log = nan(1, maxK);
    is_pad_log   = true(1, maxK);
    acc_bias_log = nan(3, maxK);

    % Sample 1 at t = 0
    k_log = 1;
    t_log(1)        = Mission_start_time;
    true_lat_log(1) = Lat_pad_deg;
    true_lon_log(1) = Lon_pad_deg;
    true_alt_log(1) = Alt_launch_m;
    gps_lla_log(:,1)= [Lat_pad_deg; Lon_pad_deg; Alt_launch_m];
    gps_new_log(1)  = false;
    is_pad_log(1)   = true;

    Cbn_pad0 = dcm_ned2body(0, deg2rad(Pitch_launch_deg), 0);
    g_pad0   = ukf_compute_local_gravity(deg2rad(Lat_pad_deg), Alt_launch_m);
    f_meas_log(:,1)   = Cbn_pad0 * [0; 0; -g_pad0];
    w_meas_log(:,1)   = Cbn_pad0 * (ukf_params.omega_e * [cos(deg2rad(Lat_pad_deg)); 0; -sin(deg2rad(Lat_pad_deg))]);
    acc_bias_log(:,1) = (acc_init_bias * 1e-3) * 9.80665;

    last_gps_time_logged = Mission_start_time;
    time_gps_prev        = -1;
    time_gs_prev         = -1;
    time_acc_prev        = -1;
    time_OBC_prev        = -1;
    accel_err_hold       = [0; 0; 0];
    gyro_true_hold       = [0; 0; 0];
    Reciever_Pos         = [Lat_pad_deg, Lon_pad_deg, Alt_launch_m];
    omega_measured_rad_raw = [0; 0; 0];
    beta_stochastic_deg_h_prev = beta_initial;
    v_netbias_mps2       = (acc_init_bias * 1e-3) * 9.80665;
    Temp_GS              = 25;

    Thrust_cmd = [0; 0; 0];
    TVC_cmd    = [0; 0; 0];
    RCS_cmd    = [0; 0; 0];

    first_gyro_call  = true;
    first_accel_call = true;

    % Atmospheric wind + 1st-order Gauss-Markov turbulence state in NED [m/s]
    wind_turb_ned = zeros(3, 1);
    wind_ned_sq_sum = zeros(3, 1);
    wind_seg_count  = 0;
    max_alpha_deg   = 0;

    nSegTotal = length(Dynamic_time_line) - 1;
    for i = 1:nSegTotal
        T_start_simulation = Dynamic_time_line(i);
        T_stop_simulation  = Dynamic_time_line(i+1);
        T_step_simulation  = simulation_update_rate;
        Time               = T_start_simulation:T_step_simulation:T_stop_simulation;

        if mod(i, 40) == 0
            progressFcn(sprintf('Running 6-DOF Dynamics... t = %.1f s', T_start_simulation));
        end

        % --- Segment Initialization / Reinitialization ---
        if i <= PAD_HOLD_SEGMENTS
            Lat_init        = Lat_pad_deg;
            Long_init       = Lon_pad_deg;
            Alt_init        = Alt_launch_m;      % Uses user-selected launch height!
            U_init          = 0; V_init = 0; W_init = 0;
            Roll_init       = 0;
            Pitch_init      = Pitch_launch_deg;  % Uses user-selected launch angle!
            Yaw_init        = 0;
            Roll_rate_init  = 0; Pitch_rate_init = 0; Yaw_rate_init = 0;
            Rocket_Mass_Prev = Mr_f;

            Exhaust_Velocity   = [ve_mag; 0; 0];
            TVC_Moment         = [0; 0; 0];
            Thrust_Engine      = [0; 0; 0];
            Mass_Flow_Rate     = 0;
            Thrust_update_rate = dynamic_update_rate;
            RCS_Moment         = [0; 0; 0];
        else
            nEnd      = min(1 + nSub, size(Altitude.Data, 1));
            Lat_init  = Lattitude.Data(nEnd);
            Long_init = Longitude.Data(nEnd);
            Alt_init  = Altitude.Data(nEnd);
            U_init    = Velocity_BF.Data(nEnd, 1);
            V_init    = Velocity_BF.Data(nEnd, 2);
            W_init    = Velocity_BF.Data(nEnd, 3);

            eul_prev = [Roll_init, Pitch_init, Yaw_init];
            eul_new  = rad2deg(Roll_Pitch_Yaw.Data(nEnd, :));
            if ~all(isfinite(eul_new)), eul_new = eul_prev; end
            Roll_init = eul_new(1); Pitch_init = eul_new(2); Yaw_init = eul_new(3);

            pqr_new = Roll_Pitch_Yaw_Rate.Data(nEnd, :);
            if ~all(isfinite(pqr_new)), pqr_new = [Roll_rate_init, Pitch_rate_init, Yaw_rate_init]; end
            Roll_rate_init = pqr_new(1); Pitch_rate_init = pqr_new(2); Yaw_rate_init = pqr_new(3);
            Rocket_Mass_Prev = max(Current_Rocket_Mass.Data(nEnd), Mr_e);

            if ~all(isfinite([Lat_init Long_init Alt_init U_init V_init W_init ...
                              Roll_init Pitch_init Yaw_init ...
                              Roll_rate_init Pitch_rate_init Yaw_rate_init Rocket_Mass_Prev]))
                stop_reason = 'non-finite state';
                break;
            end

            Exhaust_Velocity   = [ve_mag; 0; 0];
            TVC_Moment         = TVC_cmd;
            Thrust_Engine      = Thrust_cmd;
            Mass_Flow_Rate     = norm(Thrust_Engine) / norm(Exhaust_Velocity);
            Thrust_update_rate = dynamic_update_rate;
            RCS_Moment         = RCS_cmd;
        end

        % --- 6-DOF Flight Dynamics Call (Pure MATLAB ode45) ---
        if i >= PAD_HOLD_SEGMENTS
            Pdyn = struct();
            Pdyn.T_start_simulation = T_start_simulation;
            Pdyn.T_stop_simulation  = T_stop_simulation;
            Pdyn.T_step_simulation  = T_step_simulation;
            Pdyn.Lat_init = Lat_init; Pdyn.Long_init = Long_init; Pdyn.Alt_init = Alt_init;
            Pdyn.U_init = U_init; Pdyn.V_init = V_init; Pdyn.W_init = W_init;
            Pdyn.Roll_init = Roll_init; Pdyn.Pitch_init = Pitch_init; Pdyn.Yaw_init = Yaw_init;
            Pdyn.Roll_rate_init = Roll_rate_init; Pdyn.Pitch_rate_init = Pitch_rate_init;
            Pdyn.Yaw_rate_init = Yaw_rate_init;
            Pdyn.Thrust_Engine = Thrust_Engine; Pdyn.Mass_Flow_Rate = Mass_Flow_Rate;
            Pdyn.Rocket_Mass_Prev = Rocket_Mass_Prev; Pdyn.Thrust_update_rate = Thrust_update_rate;
            Pdyn.RCS_Moment = RCS_Moment; Pdyn.TVC_Moment = TVC_Moment;
            Pdyn.Mr_f = Mr_f; Pdyn.Mr_e = Mr_e;
            Pdyn.cg_x = cg_x; Pdyn.cg_y = cg_y; Pdyn.cg_z = cg_z;
            Pdyn.cg_x_e = cg_x_e; Pdyn.cg_y_e = cg_y_e; Pdyn.cg_z_e = cg_z_e;
            Pdyn.Ixx_f = Ixx_f; Pdyn.Iyy_f = Iyy_f; Pdyn.Izz_f = Izz_f;
            Pdyn.Ixx_e = Ixx_e; Pdyn.Iyy_e = Iyy_e; Pdyn.Izz_e = Izz_e;
            Pdyn.Dr = Dr; Pdyn.AERO = AERO;
            if i > PAD_HOLD_SEGMENTS && (any(abs(wind_ned_mean) > 1e-12) || any(abs(wind_turb_sigma) > 1e-12))
                % Evolve 3-axis 1st-order Gauss-Markov turbulence in NED at 0.1 s step
                phi_w = exp(-dynamic_update_rate / max(wind_turb_tau, 1e-3));
                sig_w = wind_turb_sigma .* sqrt(max(0, 1 - phi_w^2));
                wind_turb_ned = phi_w * wind_turb_ned + sig_w .* randn(3, 1);
                wind_ned_now  = wind_ned_mean + wind_turb_ned;
                wind_ned_sq_sum = wind_ned_sq_sum + wind_ned_now.^2;
                wind_seg_count  = wind_seg_count + 1;
                % Rotate NED wind into current body frame (Cbn: NED -> body)
                Cbn_wind = dcm_ned2body(deg2rad(Roll_init), deg2rad(Pitch_init), deg2rad(Yaw_init));
                Pdyn.wind_body = Cbn_wind * wind_ned_now;
            else
                Pdyn.wind_body = [0; 0; 0];
            end
            Pdyn.externalDamping = AERO_DAMPING_ON;
            if ~isempty(MATLAB_STATE), Pdyn.x0 = MATLAB_STATE; end

            DYN = rocketFlightDynamics(Pdyn);
            MATLAB_STATE = DYN.xEnd;

            Altitude                = struct('Data', DYN.Altitude);
            Lattitude               = struct('Data', DYN.Lattitude);
            Longitude               = struct('Data', DYN.Longitude);
            Velocity_BF             = struct('Data', DYN.Velocity_BF);
            Roll_Pitch_Yaw          = struct('Data', DYN.Roll_Pitch_Yaw);
            Roll_Pitch_Yaw_Rate     = struct('Data', DYN.Roll_Pitch_Yaw_Rate);
            Angular_Rate_BF_ECI     = struct('Data', DYN.Angular_Rate_BF_ECI);
            Acceleration_Body_Frame = struct('Data', DYN.Acceleration_Body_Frame);
            Current_Rocket_Mass     = struct('Data', DYN.Current_Rocket_Mass);
            Alpha_rad               = struct('Data', DYN.Alpha);
            Total_Force_Body_N      = struct('Data', DYN.Total_Force_Body_N);
            Gravity_Force_Body_N    = struct('Data', DYN.Gravity_Force_Body_N);
            DCM_be                  = struct('Data', DYN.DCM_be);

            nAvail = size(Altitude.Data, 1);
            if nAvail < 1 + nSub
                if all(isfinite(Altitude.Data(:))) && Altitude.Data(nAvail) <= 0
                    stop_reason = 'ground impact';
                else
                    stop_reason = 'non-finite state';
                end
            end
        else
            nHold = nSub + 1;
            Roll_Pitch_Yaw_Rate.Data = zeros(nHold, 3);
            Cbn_hold = dcm_ned2body(deg2rad(Roll_init), deg2rad(Pitch_init), deg2rad(Yaw_init));
            Initial_Acceleration_BF = Cbn_hold * [0; 0; 9.81];
            Acceleration_Body_Frame.Data = repmat(Initial_Acceleration_BF', nHold, 1);
            Lattitude.Data           = Lat_init * ones(nHold, 1);
            Longitude.Data           = Long_init * ones(nHold, 1);
            Altitude.Data            = Alt_init * ones(nHold, 1);
            Roll_Pitch_Yaw.Data      = repmat(deg2rad([Roll_init, Pitch_init, Yaw_init]), nHold, 1);
            Velocity_BF.Data         = zeros(nHold, 3);
            Current_Rocket_Mass.Data = Rocket_Mass_Prev * ones(nHold, 1);
            Angular_Rate_BF_ECI.Data = zeros(nHold, 3);
            DCM_be.Data              = repmat(reshape(Cbn_hold, 1, 9), nHold, 1);
            Alpha_rad.Data           = zeros(nHold, 1);
            Total_Force_Body_N.Data  = zeros(nHold, 3);
            Gravity_Force_Body_N.Data = zeros(nHold, 3);
        end

        % --- Inner 4 ms Sensor + Telemetry Logging Loop ---
        nSteps = min(nSub, size(Altitude.Data, 1));
        for j = 1:nSteps
            t_now = Time(j);

            % 1. GPS (2 Hz = every 0.5 s)
            if (abs(mod(t_now, update_rate_onboard_gps / 1000)) < 1e-9 || ...
                abs(mod(t_now, update_rate_onboard_gps / 1000) - update_rate_onboard_gps / 1000) < 1e-9) && ...
               (t_now > time_gps_prev + 1e-9)
                time_gps_prev = t_now;
                t_gps = datetime(s_Year0, s_Month0, s_Day0, s_Hours0, s_Minutes0, s_Seconds0 + time_gps_prev);
                [gpsSatPos, ~] = gnssconstellation(t_gps);
                Gps_pseudorange = pseudoranges([Lattitude.Data(j), Longitude.Data(j), Altitude.Data(j)], gpsSatPos);
                [Reciever_Pos, ~] = receiverposition(Gps_pseudorange, gpsSatPos);
                % Add realistic GPS receiver noise (1.0 m H, 1.5 m V 1-sigma, matching ukf_R)
                % MATLAB pseudoranges() is noiseless by default, which caused unrealistically
                % perfect sub-millimeter pad calibration.
                if all(isfinite(Reciever_Pos))
                    lat_gps_r = deg2rad(Reciever_Pos(1));
                    Reciever_Pos(1) = Reciever_Pos(1) + rad2deg((1.0 * randn) / ukf_params.a);
                    Reciever_Pos(2) = Reciever_Pos(2) + rad2deg((1.0 * randn) / (ukf_params.a * cos(lat_gps_r)));
                    Reciever_Pos(3) = Reciever_Pos(3) + 1.5 * randn;
                end
            end

            % 2. Gyro (125 Hz = every 8 ms)
            if (abs(mod(t_now, update_rate_onboard_gyro_8ms / 1000)) < 1e-9 || ...
                abs(mod(t_now, update_rate_onboard_gyro_8ms / 1000) - update_rate_onboard_gyro_8ms / 1000) < 1e-9) && ...
               (t_now > time_gs_prev + 1e-9)
                time_gs_prev = t_now;
                omega_true_wrt_ned = Roll_Pitch_Yaw_Rate.Data(j, :)';
                [bias_temperature, ~] = temp_compensation(Temp_GS);
                [omega_measured_rad_raw, ~, beta_stochastic_deg_h, ~, ~] = gyro_sensor_model( ...
                    rad2deg(omega_true_wrt_ned), bias_temperature, sigma_u, bias_instability, ...
                    update_rate_onboard_gyro_8ms, beta_stochastic_deg_h_prev, first_gyro_call);
                first_gyro_call = false;
                beta_stochastic_deg_h_prev = beta_stochastic_deg_h;
                gyro_true_hold = omega_true_wrt_ned;
            end

            % 3. Accelerometer (125 Hz = every 8 ms)
            if (abs(mod(t_now, update_rate_onboard_acc_8ms / 1000)) < 1e-9 || ...
                abs(mod(t_now, update_rate_onboard_acc_8ms / 1000) - update_rate_onboard_acc_8ms / 1000) < 1e-9) && ...
               (t_now > time_acc_prev + 1e-9)
                time_acc_prev = t_now;
                v_AccelTrue_BF_mps2 = Acceleration_Body_Frame.Data(j, :)';
                [v_BetaStochastic_Accel_mg, v_Accel_SF_mps2, v_netbias_mps2] = fetch_Accel_output_sim_detailed( ...
                    update_rate_onboard_acc_8ms / 1000, acc_noise_density, acc_init_bias, ...
                    acc_bias_instability, acc_gm_tau, acc_scale_ppm, acc_misalignment_mrad, ...
                    acc_nonlinear_coeff, acc_temp_coeff, acc_temp_ref, acc_g_dep_coeff, ...
                    acc_quantization_lsb, acc_bandwidth_hz, v_AccelTrue_BF_mps2, ...
                    v_Accel_SF_mps2_prev, v_BetaStochastic_Accel_mg_prev, acc_T_C, first_accel_call);
                first_accel_call = false;
                v_BetaStochastic_Accel_mg_prev = v_BetaStochastic_Accel_mg;
                v_Accel_SF_mps2_prev           = v_Accel_SF_mps2;
                accel_err_hold = v_Accel_SF_mps2 - v_AccelTrue_BF_mps2;
            end

            % 4. OBC 250 Hz tick (4 ms)
            if t_now > time_OBC_prev + 1e-9
                time_OBC_prev = t_now;
                omega_filt = first_level_compensation(omega_measured_rad_raw, Temp_GS);

                if t_now > Mission_start_time + 1e-9
                    Cbn_true = reshape(DCM_be.Data(j, :), 3, 3);
                    if i < PAD_HOLD_SEGMENTS
                        g_pad       = ukf_compute_local_gravity(deg2rad(Lat_init), Alt_init);
                        f_true_body = Cbn_true * [0; 0; -g_pad];
                        lat_r       = deg2rad(Lat_init);
                        w_true_eci  = Cbn_true * (ukf_params.omega_e * [cos(lat_r); 0; -sin(lat_r)]);
                    else
                        f_true_body = (Total_Force_Body_N.Data(j, :)' - Gravity_Force_Body_N.Data(j, :)') / Rocket_Mass_Prev;
                        w_true_eci  = Angular_Rate_BF_ECI.Data(j, :)';
                    end

                    gyro_err_now = omega_filt(:) - gyro_true_hold(:);
                    k_log = k_log + 1;
                    t_log(k_log)         = t_now;
                    f_meas_log(:, k_log) = f_true_body + accel_err_hold(:);
                    w_meas_log(:, k_log) = w_true_eci  + gyro_err_now;
                    true_lat_log(k_log)  = Lattitude.Data(j);
                    true_lon_log(k_log)  = Longitude.Data(j);
                    true_alt_log(k_log)  = Altitude.Data(j);
                    is_pad_log(k_log)    = (i < PAD_HOLD_SEGMENTS);
                    acc_bias_log(:, k_log) = v_netbias_mps2(:);

                    if (time_gps_prev > last_gps_time_logged + 1e-9) && all(isfinite(Reciever_Pos))
                        gps_lla_log(:, k_log) = Reciever_Pos(:);
                        gps_new_log(k_log)    = true;
                        last_gps_time_logged  = time_gps_prev;
                    else
                        gps_lla_log(:, k_log) = Reciever_Pos(:);
                        gps_new_log(k_log)    = false;
                    end
                end

                % Propulsion command (exact same timing as ROCKET_SIM_WITH_UKF.m)
                if i == 1
                    Thrust_cmd = [0; 0; 0];
                    TVC_cmd    = [0; 0; 0];
                    RCS_cmd    = [0; 0; 0];
                else
                    if time_OBC_prev < (T_BURNOUT - dynamic_update_rate) && Rocket_Mass_Prev > Mr_e
                        Thrust_cmd = [T_MOTOR; 0; 0];
                    else
                        Thrust_cmd = [0; 0; 0];
                    end
                    TVC_cmd = [0; 0; 0];
                    RCS_cmd = [0; 0; 0];
                end
            end

            % Track peak angle of attack during flight
            if i > PAD_HOLD_SEGMENTS && norm(Velocity_BF.Data(j, :)) > V_MIN_ALPHA
                alpha_deg_now = abs(rad2deg(Alpha_rad.Data(j)));
                if alpha_deg_now > max_alpha_deg
                    max_alpha_deg = alpha_deg_now;
                end
                % Alpha table stop guard (active by default; optional in Monte Carlo wind runs)
                if enforce_alpha_limit && isempty(stop_reason) && alpha_deg_now > ALPHA_LIMIT_DEG
                    stop_reason = sprintf('|alpha| exceeded %.0f deg table limit', ALPHA_LIMIT_DEG);
                    break;
                end
            end
        end

        if ~isempty(stop_reason), break; end
        if i > PAD_HOLD_SEGMENTS && isfinite(Alt_init) && Alt_init <= 0
            stop_reason = 'ground impact';
            break;
        end
    end

    % Trim logged arrays
    t_log        = t_log(1:k_log);
    f_meas_log   = f_meas_log(:, 1:k_log);
    w_meas_log   = w_meas_log(:, 1:k_log);
    gps_lla_log  = gps_lla_log(:, 1:k_log);
    gps_new_log  = gps_new_log(1:k_log);
    true_lat_log = true_lat_log(1:k_log);
    true_lon_log = true_lon_log(1:k_log);
    true_alt_log = true_alt_log(1:k_log);
    is_pad_log   = is_pad_log(1:k_log);
    acc_bias_log = acc_bias_log(:, 1:k_log);

    % Compute true local NED coordinates relative to launch pad
    lat0_r = deg2rad(Lat_pad_deg);
    lon0_r = deg2rad(Lon_pad_deg);
    [True_N, True_E, True_D] = ukf_latlonalt_to_ned( ...
        deg2rad(true_lat_log(:)), deg2rad(true_lon_log(:)), true_alt_log(:), ...
        lat0_r, lon0_r, Alt_launch_m);

    [apogee_m, idx_ap] = max(true_alt_log);

    fc = struct();
    fc.Pitch_launch_deg = Pitch_launch_deg;
    fc.Alt_launch_m     = Alt_launch_m;
    fc.Lat_pad_deg      = Lat_pad_deg;
    fc.Lon_pad_deg      = Lon_pad_deg;
    fc.T_IGNITION       = T_IGNITION;
    fc.T_BURNOUT        = T_BURNOUT;
    fc.time             = t_log;
    fc.f_meas           = f_meas_log;
    fc.w_meas           = w_meas_log;
    fc.gps_lla_deg      = gps_lla_log;
    fc.gps_new_fix      = gps_new_log;
    fc.true_lat_deg     = true_lat_log;
    fc.true_lon_deg     = true_lon_log;
    fc.true_alt_m       = true_alt_log;
    fc.is_pad           = is_pad_log;
    fc.acc_bias_true    = acc_bias_log;
    fc.True_N           = True_N(:)';
    fc.True_E           = True_E(:)';
    fc.True_D           = True_D(:)';
    fc.apogee_m         = apogee_m;
    fc.t_apogee         = t_log(idx_ap);
    fc.impact_range_m   = hypot(True_N(end), True_E(end));
    fc.t_impact         = t_log(end);
    fc.stop_reason      = stop_reason;
    fc.max_alpha_deg    = max_alpha_deg;
    fc.wind_ned_mean    = wind_ned_mean;
    fc.wind_turb_sigma  = wind_turb_sigma;
    if wind_seg_count > 0
        fc.wind_ned_rms = sqrt(wind_ned_sq_sum / wind_seg_count);
    else
        fc.wind_ned_rms = zeros(3, 1);
    end
end

%% =========================================================================
%  PART 2: FAST 16-STATE ES-UKF PASS WITH 3-PHASE GPS-DENIED CUTOFF
%    Phase 1: Ground Calibration on Launch Pad (0..10 s, GPS + IMU ON)
%    Phase 2: In-Flight Calibration after Launch (GPS + IMU ON)
%    Phase 3: GPS Cutoff -> IMU-Only Coast to Impact (calibrated biases!)
%% =========================================================================
function res = run_ukf_on_flight(fc, cfg)

    ukf_params = ukf_getNavParams();
    K          = numel(fc.time);
    lat0_r     = deg2rad(fc.Lat_pad_deg);
    lon0_r     = deg2rad(fc.Lon_pad_deg);
    alt0_m     = fc.Alt_launch_m;

    % Initial 16-state vector at Launch Pad
    ukf_init_state        = zeros(16, 1);
    ukf_init_state(1:4)   = ukf_euler2quat(deg2rad([0; fc.Pitch_launch_deg; 0]));
    ukf_init_state(5:7)   = [lat0_r; lon0_r; alt0_m];
    ukf_init_state(8:10)  = [0; 0; 0];
    ukf_init_state(11:13) = [0; 0; 0];
    ukf_init_state(14:16) = [0; 0; 0];

    ukf_state      = ukf_init_state;
    imu_only_state = ukf_init_state;

    ukf_P   = ukf_compute_initial_covariance();
    ukf_Q   = ukf_compute_process_noise_covariance();
    ukf_R   = ukf_compute_measurement_noise_covariance();
    ukf_cfg = ukf_get_weights(15, 1.0, 0.0, 2.0);

    true_N_end = fc.True_N(end);
    true_E_end = fc.True_E(end);

    gps_cut             = false;
    t_cutoff            = NaN;
    range_launch_cutoff = NaN;
    range_target_cutoff = NaN;
    alt_cutoff          = NaN;
    ba_at_cutoff        = [0; 0; 0];
    gps_fixes_pad       = 0;
    gps_fixes_flight    = 0;

    for k = 2:K
        dt_ukf = fc.time(k) - fc.time(k-1);
        if dt_ukf <= 1e-9, continue; end

        t_k    = fc.time(k);
        is_pad = fc.is_pad(k);
        f_col  = fc.f_meas(:, k);
        w_col  = fc.w_meas(:, k);

        % --- Determine whether GPS is allowed on this tick ---
        if is_pad
            % Phase 1: Ground Calibration on Launch Pad
            if cfg.enable_ground_cal
                [ukf_state_pred, ukf_P_pred, ukf_Y_sig, ukf_dY_sig] = ukf_predict_step( ...
                    ukf_state, ukf_P, f_col, w_col, ukf_params, ukf_Q, ukf_cfg, dt_ukf);
                if fc.gps_new_fix(k) && all(isfinite(fc.gps_lla_deg(:, k)))
                    z_gps = [deg2rad(fc.gps_lla_deg(1, k)); deg2rad(fc.gps_lla_deg(2, k)); fc.gps_lla_deg(3, k)];
                    [ukf_state, ukf_P] = ukf_update_gps( ...
                        ukf_state_pred, ukf_P_pred, ukf_Y_sig, ukf_dY_sig, z_gps, ukf_R, ukf_cfg);
                    gps_fixes_pad = gps_fixes_pad + 1;
                else
                    ukf_state = ukf_state_pred;
                    ukf_P     = ukf_P_pred;
                end
            else
                % Ground calibration disabled: hold on launch pad until ignition
                ukf_state = ukf_init_state;
            end
            % Uncalibrated Pure-IMU baseline always starts at exact launch pad at ignition
            imu_only_state = ukf_init_state;
        else
            % --- Flight Phase: Check GPS Cutoff Condition ---
            if ~gps_cut
                dist_from_launch = hypot(fc.True_N(k), fc.True_E(k));
                dist_to_target   = hypot(fc.True_N(k) - true_N_end, fc.True_E(k) - true_E_end);
                t_since_launch   = t_k - fc.T_IGNITION;

                switch cfg.gps_cutoff_mode
                    case 'Time After Launch [s]'
                        trigger = (t_since_launch >= cfg.gps_cutoff_value);
                    case 'Range from Target [m]'
                        trigger = (dist_to_target <= cfg.gps_cutoff_value);
                    case 'Range from Launch [m]'
                        trigger = (dist_from_launch >= cfg.gps_cutoff_value);
                    otherwise % 'Always ON (No Cutoff)'
                        trigger = false;
                end

                if trigger
                    gps_cut             = true;
                    t_cutoff            = t_k;
                    range_launch_cutoff = dist_from_launch;
                    range_target_cutoff = dist_to_target;
                    alt_cutoff          = fc.true_alt_m(k);
                    ba_at_cutoff        = ukf_state(14:16);
                end
            end

            % UKF Prediction Step (always runs on IMU)
            [ukf_state_pred, ukf_P_pred, ukf_Y_sig, ukf_dY_sig] = ukf_predict_step( ...
                ukf_state, ukf_P, f_col, w_col, ukf_params, ukf_Q, ukf_cfg, dt_ukf);

            % Phase 2 (GPS ON: In-Flight Cal) vs Phase 3 (GPS OFF: Pure-IMU Coast on Calibrated Biases)
            if (~gps_cut) && fc.gps_new_fix(k) && all(isfinite(fc.gps_lla_deg(:, k)))
                z_gps = [deg2rad(fc.gps_lla_deg(1, k)); deg2rad(fc.gps_lla_deg(2, k)); fc.gps_lla_deg(3, k)];
                [ukf_state, ukf_P] = ukf_update_gps( ...
                    ukf_state_pred, ukf_P_pred, ukf_Y_sig, ukf_dY_sig, z_gps, ukf_R, ukf_cfg);
                gps_fixes_flight = gps_fixes_flight + 1;
            else
                ukf_state = ukf_state_pred;
                ukf_P     = ukf_P_pred;
            end

            % Parallel Uncalibrated Pure-IMU Dead Reckoning (no GPS ever)
            imu_only_state = ukf_propagate_sigma_points(imu_only_state, f_col, w_col, ukf_params, dt_ukf);
        end
    end

    % --- Compute Final Impact Coordinates in Local NED [m] ---
    [UKF_N_end, UKF_E_end, ~] = ukf_latlonalt_to_ned(ukf_state(5), ukf_state(6), ukf_state(7), lat0_r, lon0_r, alt0_m);
    [IMU_N_end, IMU_E_end, ~] = ukf_latlonalt_to_ned(imu_only_state(5), imu_only_state(6), imu_only_state(7), lat0_r, lon0_r, alt0_m);
    [GPS_N_end, GPS_E_end, ~] = ukf_latlonalt_to_ned( ...
        deg2rad(fc.gps_lla_deg(1, end)), deg2rad(fc.gps_lla_deg(2, end)), fc.gps_lla_deg(3, end), lat0_r, lon0_r, alt0_m);

    dE_imp_ukf  = UKF_E_end - true_E_end;
    dN_imp_ukf  = UKF_N_end - true_N_end;
    dU_imp_ukf  = ukf_state(7) - fc.true_alt_m(end);
    R_imp_ukf   = hypot(dE_imp_ukf, dN_imp_ukf);
    R3D_imp_ukf = sqrt(dE_imp_ukf^2 + dN_imp_ukf^2 + dU_imp_ukf^2);

    dE_imp_imu  = IMU_E_end - true_E_end;
    dN_imp_imu  = IMU_N_end - true_N_end;
    dU_imp_imu  = imu_only_state(7) - fc.true_alt_m(end);
    R_imp_imu   = hypot(dE_imp_imu, dN_imp_imu);
    R3D_imp_imu = sqrt(dE_imp_imu^2 + dN_imp_imu^2 + dU_imp_imu^2);

    dE_imp_gps  = GPS_E_end - true_E_end;
    dN_imp_gps  = GPS_N_end - true_N_end;
    R_imp_gps   = hypot(dE_imp_gps, dN_imp_gps);

    % UKF 3-sigma horizontal uncertainty radius at impact
    sig3_N_end   = 3 * sqrt(abs(ukf_P(4, 4))) * ukf_params.a;
    sig3_E_end   = 3 * sqrt(abs(ukf_P(5, 5))) * ukf_params.a * cos(lat0_r);
    R_ukf_3sig_h = hypot(sig3_N_end, sig3_E_end);

    pct_reduction = 100 * (1 - R_imp_ukf / max(R_imp_imu, 1e-6));

    t_flight_total = fc.t_impact - fc.T_IGNITION;
    if gps_cut
        t_inflight_cal = max(0, t_cutoff - fc.T_IGNITION);
        t_imu_coast    = max(0, fc.t_impact - t_cutoff);
    else
        t_inflight_cal = t_flight_total;
        t_imu_coast    = 0;
        ba_at_cutoff   = ukf_state(14:16);
    end

    % Package results
    res = struct();
    res.cfg                 = cfg;
    res.Pitch_launch_deg    = fc.Pitch_launch_deg;
    res.Alt_launch_m        = fc.Alt_launch_m;
    res.true_downrange_m    = fc.impact_range_m;
    res.apogee_m            = fc.apogee_m;
    res.t_apogee            = fc.t_apogee;
    res.t_impact            = fc.t_impact;
    res.t_flight_total      = t_flight_total;
    res.T_IGNITION          = fc.T_IGNITION;
    res.stop_reason         = fc.stop_reason;

    res.dE_imp_ukf          = dE_imp_ukf;
    res.dN_imp_ukf          = dN_imp_ukf;
    res.dU_imp_ukf          = dU_imp_ukf;
    res.R_imp_ukf           = R_imp_ukf;
    res.R3D_imp_ukf         = R3D_imp_ukf;
    res.R_ukf_3sig_h        = R_ukf_3sig_h;

    res.dE_imp_imu          = dE_imp_imu;
    res.dN_imp_imu          = dN_imp_imu;
    res.dU_imp_imu          = dU_imp_imu;
    res.R_imp_imu           = R_imp_imu;
    res.R3D_imp_imu         = R3D_imp_imu;

    res.dE_imp_gps          = dE_imp_gps;
    res.dN_imp_gps          = dN_imp_gps;
    res.R_imp_gps           = R_imp_gps;
    res.pct_reduction       = pct_reduction;

    res.gps_was_cut                 = gps_cut;
    res.t_cutoff                    = t_cutoff;
    res.t_inflight_cal              = t_inflight_cal;
    res.t_imu_coast                 = t_imu_coast;
    res.range_from_launch_at_cutoff = range_launch_cutoff;
    res.range_to_target_at_cutoff   = range_target_cutoff;
    res.alt_at_cutoff               = alt_cutoff;
    res.gps_fixes_pad               = gps_fixes_pad;
    res.gps_fixes_flight            = gps_fixes_flight;

    res.ba_at_cutoff        = ba_at_cutoff;
    res.ba_final            = ukf_state(14:16);
    res.ba_true_mean        = mean(fc.acc_bias_true, 2, 'omitnan');
    res.bg_final_deghr      = rad2deg(ukf_state(11:13)) * 3600;
    res.true_N_end          = true_N_end;
    res.true_E_end          = true_E_end;
    res.max_alpha_deg       = fc.max_alpha_deg;
    res.wind_ned_mean       = fc.wind_ned_mean;
    res.wind_turb_sigma     = fc.wind_turb_sigma;
    res.wind_ned_rms        = fc.wind_ned_rms;
end


%% =========================================================================
%  LOCAL HELPER FUNCTIONS (EXACT ROCKET SENSORS, INERTIA & 16-STATE ES-UKF)
%% =========================================================================

    function [beta_initial,sigma_u,bias_instability,update_rate_onboard_8ms] =gyro_init_param()
        %omega_true = omega0_deg;  % Initial true body angular rates (3x1 vector in deg/s) - To be collected from SpaceCraft Dynamics
        beta_initial = 70*[0.3; 0.3; 0];     % Initial bias (3x1 vector in deg/hr)
        sigma_u = 0.15;                     % Angular Random Walk (deg/sqrt(hr))
        bias_instability = 0.3;             % Bias Instability (deg/hr)
        update_rate_onboard_8ms = 8;            % Update rate for gyro (ms)
    end

    function  [omega_measured_rad_for_onboard_8ms, beta_deg_hr,beta_stochastic_deg_h, net_bias_deg_hr,rate_noise] = gyro_sensor_model(omega_true,bias_comp, sigma_u, bias_instability, update_rate_onboard_8ms,beta_stochastic_prev, reset_persist)
        % Simulates the gyroscope measurements with noise, bias, scale factors and misalignments
        % based on the STIM210 gyroscope specifications and standard gyro model
        %
        % Inputs:
        % omega_true - True body angular rates (3x1 vector in deg/s)
        % beta_true_prev - Previous bias (3x1 vector in deg/hr)
        % sigma_u - Angular Random Walk (deg/sqrt(hr))
        % bias_instability - Bias Instability (deg/hr)
        % update_rate_ms - Update rate for onboard algorithms (ms)
        %
        % Outputs:
        % omega_measured_rad_for_onboard - Measured body angular rates (3x1 matrix in rad/s)
        % beta_deg_hr - Updated bias (3x1 vector in deg/hr)
     
        % Convert units
        Delta_t = update_rate_onboard_8ms / 1000;  % Convert ms to seconds
        omega_true_rad = deg2rad(omega_true); % Convert deg/s to rad/s
        beta_stochastic_prev_rad_s = deg2rad(beta_stochastic_prev / 3600); % Convert deg/hr to rad/s
        
        % Convert ARW from deg/sqrt(hr) to rad/sqrt(s)
        sigma_u_rad = deg2rad(sigma_u / sqrt(3600));
        
        % Convert bias instability from deg/hr to rad/s
        sigma_v = (deg2rad(bias_instability / 3600))*sqrt(1-(exp(-Delta_t/10))^2); % Noise added in bias due to bias instability 
        
        % Create scale_misalign_matrix based on STIM210 datasheet specifications
        % Scale Factor Accuracy: ±500 ppm (from STIM210 datasheet, Table 5-3)
        % Misalignment: 1 mrad for 3-axis version (from STIM210 datasheet, Table 5-3)
        
        persistent scale_factors mis_xy mis_xz mis_yx mis_yz mis_zx mis_zy
        if nargin < 7, reset_persist = false; end
        if isempty(scale_factors) || reset_persist
        % Scale factor error (±500 ppm random for each axis)
        scale_error_ppm = 500 * (2*rand(3,1) - 1);  % Random values between -500 and 500 ppm
        scale_factors = 1 + scale_error_ppm / 1e6;  % Convert ppm to ratio
        
        % Misalignment error (1 mrad as per datasheet)
        % Construct full misalignment matrix - small angle approximation
        misalignment_rad = 0.001;  % 1 mrad from datasheet
        
        % Misalignment angles (random direction within spec)
        mis_xy = misalignment_rad * (2*rand - 1);  % X-axis to Y-axis misalignment
        mis_xz = misalignment_rad * (2*rand - 1);  % X-axis to Z-axis misalignment
        mis_yx = misalignment_rad * (2*rand - 1);  % Y-axis to X-axis misalignment
        mis_yz = misalignment_rad * (2*rand - 1);  % Y-axis to Z-axis misalignment
        mis_zx = misalignment_rad * (2*rand - 1);  % Z-axis to X-axis misalignment
        mis_zy = misalignment_rad * (2*rand - 1);  % Z-axis to Y-axis misalignment
        end
        
        % Full scale and misalignment matrix (I + S)
        % Diagonal elements are scale factors
        % Off-diagonal elements are misalignments
        scale_misalign_matrix = [
            scale_factors(1), mis_yx, mis_zx;
            mis_xy, scale_factors(2), mis_zy;
            mis_xz, mis_yz, scale_factors(3)
        ] - eye(3);  % Subtract identity to get the S matrix in (I + S)
        
        % Implement the discrete-time model from equation 4.54b for bias evolution
        % β_true(k+1) = β_true(k) + σ_u * sqrt(Δt) * N_uk (Stochastic)
        beta_true_rad_s = deg2rad(bias_comp/3600); %(deterministic Bias)
        beta_stochastic_rad_s = (exp(-Delta_t/10)) *beta_stochastic_prev_rad_s + normrnd(0,sigma_v,[3,1]);%(normrnd(0, (sigma_u_rad*sqrt(Delta_t)), [3,1])); %beta_stochastic_prev_rad_s  +
        
        % Convert back to deg/hr for output
        beta_deg_hr = rad2deg(beta_true_rad_s * 3600);
        beta_stochastic_deg_h = rad2deg(beta_stochastic_rad_s * 3600);
        
        % Implement the discrete-time model from equation 4.54a for rate measurement
        % ω(k+1) = ω_true(k+1) + (1/2)(β_true(k+1) + β_true(k)) + sqrt(σ_v^2/Δt + (1/12)σ_u^2*Δt) * N_vk
        
        % Apply scale factors and misalignments to true rate (Eq. 4.34)
        % ω = (I3 + S_true) * ω_true + β_true + η_v
        scaled_omega_true_rad = (eye(3) + scale_misalign_matrix) * omega_true_rad;
        
        % Total bias between deterministric and stochastic
        net_bias_rad_s = (beta_true_rad_s + beta_stochastic_prev_rad_s);
        net_bias_deg_hr = rad2deg(net_bias_rad_s * 3600);    
        
        % Rate measurement noise term from Eq. 4.52
        % c^2 = σ_v^2/Δt + (1/12)σ_u^2*Δt
        %noise_stdev = sqrt((sigma_v^2/Delta_t) + ((1/12) * sigma_u_rad^2 * Delta_t));
        
        % Generate measurement noise
        rate_noise =  normrnd(0,(sigma_u_rad/sqrt(Delta_t)),[3,1]);%normrnd(0, noise_stdev, [3,1]); % Angular random walk
        
        % Combine to get measured angular rate (Eq. 4.54a)
        omega_measured_rad = scaled_omega_true_rad + net_bias_rad_s+ rate_noise;
        
        % Return the measured angular rate
        omega_measured_rad_for_onboard_8ms = omega_measured_rad;
    
    end

    function [bias_comp, sf_comp] = temp_compensation(temperature)
        % Temperature compensation based on STIM210 datasheet
        % Input: temperature in Celsius
        % Output: bias_comp in deg/hr for each axis, sf_comp as scale factor correction
        
        % Temperature reference point
        T_ref = 25; % Reference temperature in degrees C
        
        % Create lookup table from datasheet graphs (Figure 5-4 approximation)
        % These values are extracted from the STIM210 datasheet graphs
        temp_points = [-40, -20, 0, 25, 40, 60, 85];
        
        % Bias drift coefficients for each axis (deg/hr per degree C)
        % Values approximated from Fig 5-4
        x_bias_coeff = [12, 8, 4, 0, 5, 10, 15]; 
        y_bias_coeff = [10, 6, 2, 0, 3, 8, 12];
        z_bias_coeff = [14, 9, 5, 0, 6, 12, 18];
        
        % Scale factor accuracy variation with temperature (ppm per degree C)
        % Values based on datasheet
        x_sf_coeff = [300, 200, 100, 0, 100, 200, 300];
        y_sf_coeff = [300, 200, 100, 0, 100, 200, 300];
        z_sf_coeff = [300, 200, 100, 0, 100, 200, 300];
        
        % Interpolate for current temperature
        x_bias = interp1(temp_points, x_bias_coeff, temperature, 'linear', 'extrap');
        y_bias = interp1(temp_points, y_bias_coeff, temperature, 'linear', 'extrap');
        z_bias = interp1(temp_points, z_bias_coeff, temperature, 'linear', 'extrap');
        
        x_sf = interp1(temp_points, x_sf_coeff, temperature, 'linear', 'extrap');
        y_sf = interp1(temp_points, y_sf_coeff, temperature, 'linear', 'extrap');
        z_sf = interp1(temp_points, z_sf_coeff, temperature, 'linear', 'extrap');
        
        % Apply temperature difference from reference
        bias_comp = [x_bias; y_bias; z_bias];
        sf_comp = [1 + x_sf/1e6; 1 + y_sf/1e6; 1 + z_sf/1e6];
    end

    function [omega_compensated_first_level] = first_level_compensation(omega_meas_rad, temperature)
        % First-level compensation based on ground calibration and temperature effects
        % 
        % Inputs:
        %   omega_raw - Raw gyro measurements (3x1 vector in deg/s)
        %   beta_true_prev - Previous bias estimate (3x1 vector in deg/hr)
        %   sigma_u - Angular Random Walk (deg/sqrt(hr))
        %   bias_instability - Bias Instability (deg/hr)
        %   update_rate_ms - Update rate (ms)
        %   temperature - Current temperature (degrees C)
        %
        % Outputs:
        %   omega_compensated_first_level - Compensated angular rates (3x1 vector in rad/s)
        %   beta_deg_hr - Updated bias estimate (3x1 vector in deg/hr)
            
        % Temperature compensation based on STIM210 datasheet
        % Input: temperature in Celsius
        % Output: bias_comp in deg/hr for each axis, sf_comp as scale factor correction
        
        % Temperature reference point
        T_ref = 25; % Reference temperature in degrees C
        
        % Create lookup table from datasheet graphs (Figure 5-4 approximation)
        % These values are extracted from the STIM210 datasheet graphs
        temp_points = [-40, -20, 0, 25, 40, 60, 85];
        
        % Bias drift coefficients for each axis (deg/hr per degree C)
        % Values approximated from Fig 5-4
        x_bias_coeff = [12, 8, 4, 0, 5, 10, 15]; 
        y_bias_coeff = [10, 6, 2, 0, 3, 8, 12];
        z_bias_coeff = [14, 9, 5, 0, 6, 12, 18];
        
        % Scale factor accuracy variation with temperature (ppm per degree C)
        % Values based on datasheet
        %x_sf_coeff = [300, 200, 100, 0, 100, 200, 300];
        %y_sf_coeff = [300, 200, 100, 0, 100, 200, 300];
        %z_sf_coeff = [300, 200, 100, 0, 100, 200, 300];
        
        % Interpolate for current temperature
        x_bias = interp1(temp_points, x_bias_coeff, temperature, 'linear', 'extrap');
        y_bias = interp1(temp_points, y_bias_coeff, temperature, 'linear', 'extrap');
        z_bias = interp1(temp_points, z_bias_coeff, temperature, 'linear', 'extrap');
        
        %x_sf = interp1(temp_points, x_sf_coeff, temperature, 'linear', 'extrap');
        %y_sf = interp1(temp_points, y_sf_coeff, temperature, 'linear', 'extrap');
        %z_sf = interp1(temp_points, z_sf_coeff, temperature, 'linear', 'extrap');
        
        % Apply temperature difference from reference
        CALIB_RESIDUAL = 0.0;
        bias_comp = [x_bias; y_bias; z_bias] * (1 - CALIB_RESIDUAL);
        %sf_comp = [1 + x_sf/1e6; 1 + y_sf/1e6; 1 + z_sf/1e6] * (temperature - T_ref);
        
        % Get temperature compensation values from lookup table
        bias_temp_comp_rad_s = deg2rad(bias_comp/3600); % Convert deg/hr to rad/s
                   
        % Apply bias compensation (subtract known temperature-dependent bias)
        omega_compensated_rad = omega_meas_rad -bias_temp_comp_rad_s;
        
        % Apply scale factor compensation (correct for temperature-dependent scale factors)
        % for i = 1:3
        %     if sf_comp(i) ~= 0
        %         omega_compensated_rad(i) = omega_compensated_rad(i) / sf_comp(i);
        %     end
        % end
        
        % Return compensated measurements in appropriate units (rad/s)
        omega_compensated_first_level = omega_compensated_rad;
    end

function [v_BetaStochastic_Accel_mg, v_Accel_SF_mps2, v_netbias_mps2] = ...
    fetch_Accel_output_sim_detailed(dt, ...
        noise_density_mg_per_sqrtHz, init_bias_mg, bias_instability_mg, gm_time_constant_s, ...
        scale_ppm, ...
        misalignment_mrad, ...
        nonlinear_coeff, ...
        temp_coeff_mps2_per_C, temp_ref_C, ...
        g_dep_coeff_mps2_per_g, ...
        quantization_lsb_mps2, bandwidth_hz, ...
        v_AccelTrue_BF_mps2,v_Accel_SF_mps2_prev,v_BetaStochastic_Accel_mg_prev, T_C, reset_persist)

% --- Constants ------------------------------------------------------------
g = 9.80665; % [m/s^2]

% --- Noise density conversion ---------------------------------------------
sigma_noise_mps2 = (noise_density_mg_per_sqrtHz * 1e-6 * g) / sqrt(dt);

% --- Gauss-Markov stochastic bias -----------------------------------------
phi = exp(-dt / gm_time_constant_s);
sigma_beta_ss_mps2 = (bias_instability_mg * 1e-3) * g; % steady-state std
sigma_w_mps2 = sigma_beta_ss_mps2 * sqrt(1 - phi^2);

beta_prev = (v_BetaStochastic_Accel_mg_prev * 1e-3) * g; % Fixed unit conversion: mg -> m/s^2
w_k = sigma_w_mps2 .* randn(3,1);
beta_k = phi .* beta_prev + w_k;

% --- Deterministic error transforms ---------------------------------------
% Scale factor (ppm)

persistent M_scale M_mis
if nargin < 18, reset_persist = false; end
if isempty(M_scale) || reset_persist

sf_rand = (2*rand(3,1)-1) .* scale_ppm(:);

M_scale = diag(1 + (sf_rand ./ 1e6));

% Misalignment
mis_vals = (2*rand(6,1)-1) * misalignment_mrad / 1000; % rad

Mis = [  0,   mis_vals(3), mis_vals(5);
       mis_vals(1),   0,   mis_vals(6);
       mis_vals(2), mis_vals(4),   0   ];
M_mis = eye(3) + Mis;

end

% Nonlinearity coeff (quadratic term, per-axis)
k2 = nonlinear_coeff(:);

% --- Bias terms -----------------------------------------------------------
init_bias_mps2 = (init_bias_mg(:) * 1e-3) * g;
bias_temp_mps2 = temp_coeff_mps2_per_C(:) .* (T_C - temp_ref_C);
a_norm_g = norm(v_AccelTrue_BF_mps2) / g;
bias_gdep_mps2 = g_dep_coeff_mps2_per_g(:) .* a_norm_g;
beta_deterministic = init_bias_mps2 + bias_temp_mps2 + bias_gdep_mps2;

% --- Transform true acceleration ------------------------------------------
v_scaled_mps2 = M_scale * (M_mis * v_AccelTrue_BF_mps2);

v_after_nl_mps2 = v_scaled_mps2 + k2.*(v_scaled_mps2.^2);

% --- Add biases & noise ---------------------------------------------------
v_netbias_mps2 = beta_deterministic + beta_k;
v_meas_noise_mps2 = sigma_noise_mps2 .* randn(3,1);
v_raw_meas_mps2 = v_after_nl_mps2 + v_netbias_mps2 + v_meas_noise_mps2;

% --- Low-pass filter (bandwidth) ------------------------------------------

if bandwidth_hz > 0
    tau_lp = 1 / (2*pi*bandwidth_hz);
    alpha_lp = exp(-dt / tau_lp);
    v_lp = alpha_lp * v_Accel_SF_mps2_prev + (1 - alpha_lp) * v_raw_meas_mps2;
else
    v_lp = v_raw_meas_mps2;
    alpha_lp = NaN;
end

% --- Quantization ---------------------------------------------------------
if quantization_lsb_mps2 > 0
    q = quantization_lsb_mps2;
    v_quant = round(v_lp ./ q) .* q;
else
    v_quant = v_lp;
end

% --- Outputs --------------------------------------------------------------
v_Accel_SF_mps2 = v_quant;
v_BetaStochastic_Accel_mg = (beta_k ./ g) * 1000; % convert to mg
end

function Cbn = dcm_ned2body(phi, theta, psi)
% DCM from NED to body using 3-2-1 (yaw-pitch-roll)
cphi = cos(phi);  sphi = sin(phi);
cth  = cos(theta); sth  = sin(theta);
cpsi = cos(psi);  spsi = sin(psi);

Cbn = [ cth*cpsi,                     cth*spsi,                     -sth;
        sphi*sth*cpsi - cphi*spsi,    sphi*sth*spsi + cphi*cpsi,    sphi*cth;
        cphi*sth*cpsi + sphi*spsi,    cphi*sth*spsi - sphi*cpsi,    cphi*cth ];
end

function [Ixx_f,Ixx_e,Iyy_f,Iyy_e,Izz_f,Izz_e] = rocket_inertia_buildup(verbose_mode)
if nargin < 1, verbose_mode = true; end
%ROCKET_INERTIA_BUILDUP  Vehicle inertia from component MASS and STATION only.
%
%   The only component data available is a mass and an axial station for each
%   part - the same two columns that produce the CG. Nothing else is assumed.
%
%       M    = sum( m_i )                          exact
%       x_cg = sum( m_i * x_i ) / M                exact
%       Iyy  = Izz = sum( m_i * (x_i - x_cg)^2 )   point-mass form
%
%   Iyy/Izz omit each part's own transverse inertia about its own centroid.
%   For a vehicle of fineness ratio 18 the m*d^2 term dominates, so the omission
%   is worth about 3-6% and biases LOW - the vehicle is slightly stiffer in
%   pitch than this reports, never softer.
%
%   Ixx CANNOT BE OBTAINED FROM THIS DATA. Every mass sits on the centreline,
%   so the parallel-axis term along x is identically zero and the point-mass
%   form returns Ixx = 0. Roll inertia is set purely by how mass is distributed
%   RADIALLY, which the component list does not record. One assumption is
%   therefore unavoidable, and it is isolated in a single parameter below.
%
%   IXX_RADIAL_MODEL selects it, using the one radius that IS known - the body
%   radius, Dr/2 = 40 mm:
%       'solid'  Ixx = 0.5 * m * r^2    mass filling the cross-section
%       'shell'  Ixx = 1.0 * m * r^2    mass concentrated at the skin
%   The truth lies between. 'solid' is the conservative choice for roll
%   response: it gives the SMALLEST Ixx, so the largest roll acceleration for a
%   given moment. If you obtain a real Ixx from CAD, put it in IXX_OVERRIDE and
%   the assumption drops out entirely.
IXX_RADIAL_MODEL = 'solid';     % 'solid' | 'shell'
IXX_OVERRIDE     = [];          % [Ixx_full Ixx_empty] in kg m^2, or [] to model
R_BODY           = 0.040;       % [m] body radius, = Dr/2. The only radius used.

% name              mass [kg]   station [m]   isPropellant
C = { ...
 'fuse'             0.21783     -0.09259      false
 'warhead'          2.95941     -0.36391      false
 'warhead_body'     1.00192     -0.36728      false
 'head_end'         0.65477     -0.63389      false
 'rocket_motor'     0.79223     -0.94433      false
 'lock_pin_20mm'    0.12888     -0.94433      false
 'M4_12_screw'      0.02521     -0.94433      false
 'propellant'       3.10253     -0.94433      true
 'nozzle_liner'     0.13830     -1.27033      false
 'nozzle_body'      2.27357     -1.29664      false
 'torsion_rod'      0.02255     -1.33095      false
 'spring'           0.02238     -1.33733      false
 'fins'             0.34994     -1.33835      false
};

[Mf,cgf,Iyy_f,Ixx_f] = local_assemble(C,true ,IXX_RADIAL_MODEL,R_BODY);
[Me,cge,Iyy_e,Ixx_e] = local_assemble(C,false,IXX_RADIAL_MODEL,R_BODY);
Izz_f = Iyy_f;  Izz_e = Iyy_e;      % axisymmetric: no data distinguishes them
if ~isempty(IXX_OVERRIDE)
    Ixx_f = IXX_OVERRIDE(1);  Ixx_e = IXX_OVERRIDE(2);
end

if verbose_mode
    fprintf('\n--- inertia from component mass and station ----------------------\n');
    fprintf(' FULL   M=%8.5f kg  cg=%+8.5f m   Iyy=Izz=%8.5f kg m^2\n', Mf,cgf,Iyy_f);
    fprintf(' EMPTY  M=%8.5f kg  cg=%+8.5f m   Iyy=Izz=%8.5f kg m^2\n', Me,cge,Iyy_e);
    fprintf(' CG travel over the burn: %+.4f m\n', cge-cgf);
    if isempty(IXX_OVERRIDE)
        fprintf(' Ixx  %8.6f full / %8.6f empty  <- ASSUMED: %s cylinder at r=%.3f m\n', ...
                Ixx_f, Ixx_e, IXX_RADIAL_MODEL, R_BODY);
        fprintf('      not derivable from mass and station. shell model would give\n');
        fprintf('      %8.6f / %8.6f. set IXX_OVERRIDE if you have a CAD value.\n', ...
                2*Ixx_f, 2*Ixx_e);
    else
        fprintf(' Ixx  %8.6f full / %8.6f empty  <- from IXX_OVERRIDE\n', Ixx_f, Ixx_e);
    end
    fprintf('------------------------------------------------------------------\n\n');
end
end

function [M,cg,Iyy,Ixx] = local_assemble(C,withProp,model,r)
%LOCAL_ASSEMBLE  mass, CG and inertia from the mass/station list alone.
n = size(C,1);
m = zeros(n,1);  x = zeros(n,1);
for k = 1:n
    m(k) = C{k,2};
    if C{k,4} && ~withProp, m(k) = 0; end
    x(k) = C{k,3};
end
M   = sum(m);
cg  = sum(m.*x)/M;
Iyy = sum(m.*(x-cg).^2);          % exact point-mass transverse inertia
switch lower(model)
    case 'shell', Ixx = M*r^2;
    otherwise,    Ixx = 0.5*M*r^2;
end
end

function [roll_deg, pitch_deg, yaw_deg] = dcm2euler321_safe(dcm_row)
%DCM2EULER321_SAFE  3-2-1 Euler angles from a DCM, gimbal-lock safe.
%
%   dcm_row : 1x9 row, column-major, from DCM_be (NED -> body), matching
%             dcm_ned2body above. DCM_bf from the 6DOF block is ECEF -> body.
%
%   The ordinary extraction
%       theta = asin(-R13);  phi = atan2(R23,R33);  psi = atan2(R12,R11)
%   fails at theta = +/-90 because R23, R33, R12 and R11 all go to zero and
%   atan2(0,0) is undefined. Here the asin argument is clamped to [-1,1] (it can
%   drift outside by rounding) and the degenerate branch is handled explicitly:
%   with cos(theta) = 0 only the combination phi -/+ psi is observable, so phi is
%   set to zero and the whole rotation is put into psi. That reproduces the SAME
%   rotation matrix, so nothing is lost - the block rebuilds R from these angles
%   anyway.

R = reshape(dcm_row(:),3,3);

s_th = -R(1,3);
s_th = max(min(s_th,1),-1);          % clamp: rounding can push it past +/-1
pitch = asin(s_th);

if abs(s_th) > 1 - 1e-8              % gimbal lock: cos(pitch) ~ 0
    roll = 0;
    yaw  = atan2(-R(2,1), R(2,2));   % works for both +90 and -90
else
    roll = atan2(R(2,3), R(3,3));
    yaw  = atan2(R(1,2), R(1,1));
end

roll_deg  = rad2deg(roll);
pitch_deg = rad2deg(pitch);
yaw_deg   = rad2deg(yaw);
end

function [apogee_m, t_apogee, range_m, t_impact, maxMach, maxq] = ...
         predict_trajectory(Mr_f, Mr_e, T, ve, tb, gam0_deg, Dr, h0)
%PREDICT_TRAJECTORY  2-DOF gravity-turn reference for the preflight block.
%
%   Point mass following its velocity vector (alpha ~ 0, which is what a
%   statically stable vehicle does), standard atmosphere, and the axial force
%   coefficient from the model's Ca table at alpha = 0. It is a reference to
%   compare the 6-DOF run against, not a replacement for it.

mach_bp = [0.3 0.8 1.2 1.7 2.2];
Ca0     = [0.45662 0.45184 0.73064 0.66399 0.60698];   % |Ca| at alpha = 0
S       = 0.25*pi*Dr^2;
g0      = 9.80665;
mdot    = T/ve;
dt      = 0.001;

t = 0; h = h0; x = 0; V = 1e-6; m = Mr_f;
gam = deg2rad(gam0_deg);
apogee_m = h0; t_apogee = 0; maxMach = 0; maxq = 0;

while h > 0 && t < 600
    if h < 11000
        Tk = 288.15 - 0.0065*h;  p = 101325*(Tk/288.15)^5.2559;
    else
        Tk = 216.65;             p = 22632*exp(-g0*(h-11000)/(287.05*216.65));
    end
    rho = p/(287.05*Tk);
    a   = sqrt(1.4*287.05*Tk);
    M   = V/a;
    q   = 0.5*rho*V^2;
    Cd  = interp1(mach_bp, Ca0, min(max(M,mach_bp(1)),mach_bp(end)));
    D   = q*S*Cd;

    if t < tb
        Th = T;  m = max(m - mdot*dt, Mr_e);
    else
        Th = 0;
    end

    V   = V   + ((Th - D)/m - g0*sin(gam))*dt;
    gam = gam - (g0*cos(gam)/max(V,1))*dt;
    h   = h + V*sin(gam)*dt;
    x   = x + V*cos(gam)*dt;
    t   = t + dt;

    if q > maxq,    maxq = q;    end
    if M > maxMach, maxMach = M; end
    if h > apogee_m, apogee_m = h; t_apogee = t; end
end
range_m  = x;
t_impact = t;
end

function [Cmq,Cnr,Clp,CNa,SM] = aero_damping_from_tables(AERO,Dr,S_ref)
%AERO_DAMPING_FROM_TABLES  rate derivatives from the static tables only.
%
%   Returns Cmq, Cnr, CNa and SM as VECTORS over the Mach breakpoints, not as
%   single averaged numbers. Averaging them was wrong: across your tables CNa
%   runs 8.7 to 12.9 /rad and the static margin runs 0.76 to 3.53 calibres, so
%   Cmq varies from -308 at M0.8 to -10 at M2.2 - a factor of 30. A single mean
%   is roughly half the correct value in the regime this vehicle actually flies.
%
%   PITCH/YAW. A pitch rate q makes the centre of pressure, a distance l aft of
%   the CG, see extra local incidence dalpha = q*l/V. The resulting normal force
%   opposes the rotation. Non-dimensionalising against qhat = q*d/(2V):
%
%         Cmq = -2 * CNa * (l/d)^2
%
%   CNa and Cm_alpha are least-squares slopes across the linear part of YOUR Cn
%   and Cm tables at each Mach, and the static margin follows as -Cm_a/CNa.
%   Taking it from the slopes rather than from one row of the Xcp table avoids
%   depending on the alpha = 0 row that S-3 had to synthesise where C_N -> 0
%   made it a 0/0. The one modelling choice is that the whole normal-force slope
%   acts at the CP, which ignores the body's own contribution and therefore
%   UNDER-estimates the damping, typically by 20-40%.
%
%   ROLL. There is no roll-rate derivative anywhere in your aero data and
%   nothing in the static tables can produce one. Clp is set to ZERO and
%   flagged rather than manufactured.
CNa = table_slope(AERO.Cn);            % [per rad], one per Mach breakpoint
Cma = table_slope(AERO.Cm);            % [per rad], one per Mach breakpoint
SM  = -Cma./CNa;                       % static margin [calibres], per Mach
Cmq = -2*CNa.*SM.^2;
Cnr = Cmq;                             % axisymmetric: yaw mirrors pitch
% ROLL DAMPING. There is no roll-rate derivative anywhere in the tables, and
% nothing in a static deck can produce one - Clp is an independent measurement.
% It is NOT estimated from fin geometry here, because no fin geometry is
% available: the supplied data is coefficients and component masses only.
%
% Clp is therefore ZERO unless you supply it. Set CLP_SUPPLIED below to a value
% you have measured or had computed, either as a scalar or as one entry per
% Mach breakpoint, and it will be Mach-scheduled exactly like Cmq. Sources, in
% order of preference:
%   1. the tool that generated these tables - Missile DATCOM outputs CLLP as a
%      standard damping derivative, one extra line in the input deck
%   2. flight telemetry: fit the roll-rate decay time constant tau, then
%         Clp = -2*Ixx*V / (q*S*d^2*tau)
%   3. CFD or wind tunnel
%
% Until then Clp = 0. Note what that means for the run: a nonzero Cl has
% NOTHING opposing it, so roll accumulates without bound. That is a property of
% the deck, not of the vehicle - a finned rocket damps roll strongly.
CLP_SUPPLIED = [];              % [] or scalar or 1-per-Mach vector
if isempty(CLP_SUPPLIED)
    Clp = 0;
else
    Clp = CLP_SUPPLIED(:)';
    if isscalar(Clp), Clp = Clp*ones(1,numel(CNa)); end
end
if S_ref <= 0 || Dr <= 0, warning('reference geometry is not positive.'); end
end

function sl = table_slope(Tb)
%TABLE_SLOPE  least-squares slope of a table about dimension-1 zero, per Mach.
%   Fitted over the inner breakpoints where the data is linear. Breakpoints are
%   stored in radians, so the slope is per radian. Returns a row vector with one
%   entry per Mach column - deliberately NOT averaged, because these vary by a
%   factor of several across the Mach range.
x  = Tb.b1(:);
in = abs(x) <= max(abs(x))*0.75 + eps;   % drop the outermost stations
X  = [x(in) ones(sum(in),1)];
sl = zeros(1,size(Tb.T,2));
for c = 1:size(Tb.T,2)
    p     = X\Tb.T(in,c);
    sl(c) = p(1);
end
end

function params = ukf_getNavParams()
    params.g       = 9.80665;
    params.omega_e = 7.292115e-5;
    params.a       = 6378137.0;
    params.f       = 1/298.257223563;
    params.b       = params.a * (1 - params.f);
    params.e2      = (params.a^2 - params.b^2) / params.a^2;
    params.e       = abs(sqrt(params.e2));
end

function cfg = ukf_get_weights(n, alpha, beta, kappa)
    lam       = alpha^2 * (n + kappa) - n;
    cfg.n     = n;
    cfg.gamma = sqrt(n + lam);
    cfg.Wm    = repmat(1 / (2 * (n + lam)), 1, 2*n + 1);
    cfg.Wc    = cfg.Wm;
    cfg.Wm(1) = lam / (n + lam);
    cfg.Wc(1) = lam / (n + lam) + (1 - alpha^2 + beta);
end

function P0 = ukf_compute_initial_covariance()
    % Tuned for Sounding Rocket IMU (STIM210 Gyro + MPU-9250 Accel) & GPS:
    %   Attitude (1:3)   : 0.2 deg (1-sigma) initial alignment uncertainty
    %   Position (4:6)   : ~1 m horizontal & vertical
    %   Velocity (7:9)   : 0.05 m/s on launch pad
    %   Gyro Bias (10:12): 50 deg/hr (covers STIM210 ~21 deg/hr bias)
    %   Accel Bias(13:15): 1.0 m/s^2 (~100 mg, covers MPU-9250 [50,-30,80] mg bias)
    a_e = 6378137.0;
    P0 = diag([ ...
        (deg2rad(0.2))^2,  (deg2rad(0.2))^2,  (deg2rad(0.2))^2, ...
        (1.0 / a_e)^2,     (1.0 / a_e)^2,     1.0^2, ...
        0.05^2,            0.05^2,            0.05^2, ...
        (deg2rad(50/3600))^2, (deg2rad(50/3600))^2, (deg2rad(50/3600))^2, ...
        1.0^2,             1.0^2,             1.0^2 ]);
end

function Q = ukf_compute_process_noise_covariance()
    % Matched to STIM210 Gyro (ARW = 0.15 deg/sqrt(hr), BI = 0.3 deg/hr)
    % and MPU-9250 Accel (100 ug/sqrt(Hz) + 50 Hz LPF / 500 ppm SF at 73 g burn)
    Q = zeros(15);
    Q(1:3,   1:3)   = (deg2rad(0.02))^2     * eye(3);
    Q(7:9,   7:9)   = (0.20)^2              * eye(3);
    Q(10:12, 10:12) = (deg2rad(2.0/3600))^2 * eye(3);
    Q(13:15, 13:15) = (0.014)^2             * eye(3); % Exact 10 mg / 100 s GM PSD
end

function R = ukf_compute_measurement_noise_covariance()
    % GPS measurement noise covariance [Lat_rad^2, Lon_rad^2, Alt_m^2]
    a_e       = 6378137.0;
    lat_ref_r = deg2rad(13.742378);
    R = diag([(1.0 / a_e)^2, (1.0 / (a_e * cos(lat_ref_r)))^2, 1.5^2]);
end

function g = ukf_compute_local_gravity(lat_rad, h)
    s2L = sin(lat_rad).^2;
    g0  = 9.780327 * (1 + 5.3024e-3 * s2L - 5.8e-6 * sin(2 * lat_rad).^2);
    g_h = -(3.0877e-6 - 4.4e-9 * s2L) .* h + 7.2e-14 * (h.^2);
    g   = g0 + g_h;
end

function [x_pred, P_pred, Y, dY] = ukf_predict_step(x, P, f_meas, w_meas, params, Q, cfg, dt)
    n     = cfg.n;
    M     = 2 * n + 1;
    gamma = cfg.gamma;
    Wm    = cfg.Wm(:);
    Wc    = cfg.Wc;

    % 1. Symmetrized Cholesky square root (with eigenvalue PSD fallback)
    P_sym = 0.5 * (P + P');
    [L, flag] = chol(P_sym, 'lower');
    if flag ~= 0
        [V, D] = eig(P_sym);
        d_clamped = max(real(diag(D)), 1e-18);
        P_sym = real(V * diag(d_clamped) * V');
        P_sym = 0.5 * (P_sym + P_sym');
        L = chol(P_sym, 'lower');
    end

    % 2. Generate 2n+1 = 31 sigma points on SO(3) x R^12 via boxplus
    X_sig = zeros(16, M);
    X_sig(:, 1) = x;
    for k = 1:n
        dx = gamma * L(:, k);
        X_sig(:, k + 1)     = ukf_boxplus(x,  dx);
        X_sig(:, n + k + 1) = ukf_boxplus(x, -dx);
    end

    % 3. Propagate all 31 sigma points simultaneously through exact nonlinear INS
    Y = ukf_propagate_sigma_points(X_sig, f_meas, w_meas, params, dt);

    % 4. Weighted mean on manifold (iterative intrinsic quaternion mean + linear mean)
    q_mean = Y(1:4, 1);
    for it = 1:2
        e_bar = zeros(3, 1);
        for k = 1:M
            dq = ukf_qmult(ukf_qconj(q_mean), Y(1:4, k));
            e_bar = e_bar + Wm(k) * ukf_quat2rotvec(dq);
        end
        q_mean = ukf_qmult(q_mean, ukf_rotvec2quat(e_bar));
        q_mean = q_mean / norm(q_mean);
    end
    x_pred       = zeros(16, 1);
    x_pred(1:4)  = q_mean;
    x_pred(5:16) = Y(5:16, :) * Wm;

    % 5. Compute error-state deviations & predicted covariance
    dY = zeros(15, M);
    for k = 1:M
        dY(:, k) = ukf_boxminus(Y(:, k), x_pred);
    end
    P_pred = (dY .* Wc) * dY' + Q * dt;
    P_pred = 0.5 * (P_pred + P_pred');
end

function [x_upd, P_upd] = ukf_update_gps(x_pred, P_pred, Y_sig, dY_sig, z_gps, R, cfg)
    Wm = cfg.Wm(:);
    Wc = cfg.Wc;

    % Measurement sigma points h(Y) = LLA [Lat_rad; Lon_rad; Alt_m]
    Z_sig  = Y_sig(5:7, :);
    z_pred = Z_sig * Wm;
    dZ     = Z_sig - z_pred;

    P_zz = (dZ .* Wc) * dZ' + R;
    P_zz = 0.5 * (P_zz + P_zz');
    P_xz = (dY_sig .* Wc) * dZ';

    K     = P_xz / P_zz;
    innov = z_gps(:) - z_pred;
    dx    = K * innov;

    x_upd = ukf_boxplus(x_pred, dx);

    % Stabilized covariance update (Joseph-equivalent for linear LLA observation)
    H_lla = [zeros(3), eye(3), zeros(3, 9)];
    I_KH  = eye(15) - K * H_lla;
    P_upd = I_KH * P_pred * I_KH' + K * R * K';
    P_upd = 0.5 * (P_upd + P_upd');
end

function Y = ukf_propagate_sigma_points(X, f_meas, w_meas, params, dt)
    % Vectorized nonlinear 6-DOF INS mechanization across all M columns of X (16 x M)
    q1  = X(1, :);  q2  = X(2, :);  q3  = X(3, :);  q4  = X(4, :);
    lat = X(5, :);  lon = X(6, :);  alt = X(7, :);
    vN  = X(8, :);  vE  = X(9, :);  vD  = X(10, :);
    bg  = X(11:13, :);
    ba  = X(14:16, :);

    % Body-to-NED DCM elements (dcm_bn = dcm_nb')
    c11 = q1.^2 - q2.^2 - q3.^2 + q4.^2;
    c12 = 2 * (q1.*q2 - q3.*q4);
    c13 = 2 * (q1.*q3 + q2.*q4);
    c21 = 2 * (q1.*q2 + q3.*q4);
    c22 = -q1.^2 + q2.^2 - q3.^2 + q4.^2;
    c23 = 2 * (q2.*q3 - q1.*q4);
    c31 = 2 * (q1.*q3 - q2.*q4);
    c32 = 2 * (q2.*q3 + q1.*q4);
    c33 = -q1.^2 - q2.^2 + q3.^2 + q4.^2;

    % Specific force in NED frame: f_ned = dcm_bn * (f_meas - ba)
    fb = f_meas(:) - ba;
    aN = c11.*fb(1,:) + c12.*fb(2,:) + c13.*fb(3,:);
    aE = c21.*fb(1,:) + c22.*fb(2,:) + c23.*fb(3,:);
    aD = c31.*fb(1,:) + c32.*fb(2,:) + c33.*fb(3,:);

    % WGS84 radii of curvature & Earth/transport rate in NED
    sL    = sin(lat);  cL = cos(lat);  tL = tan(lat);
    denom = 1 - params.e2 * (sL.^2);
    R_lat = params.a * (1 - params.e2) ./ (denom.^1.5);
    R_lon = params.a ./ sqrt(denom);
    we    = params.omega_e;

    wni_N =  we * cL + vE ./ (R_lon + alt);
    wni_E = -vN ./ (R_lat + alt);
    wni_D = -we * sL - vE .* tL ./ (R_lon + alt);

    % Rotate omega_ni_n into body frame: dcm_nb * omega_ni_n = dcm_bn' * omega_ni_n
    wni_bx = c11.*wni_N + c21.*wni_E + c31.*wni_D;
    wni_by = c12.*wni_N + c22.*wni_E + c32.*wni_D;
    wni_bz = c13.*wni_N + c23.*wni_E + c33.*wni_D;

    wbi = w_meas(:) - bg;
    wx  = wbi(1,:) - wni_bx;
    wy  = wbi(2,:) - wni_by;
    wz  = wbi(3,:) - wni_bz;

    % Exact exponential-map quaternion integration
    th      = sqrt(wx.^2 + wy.^2 + wz.^2) * dt;
    half_th = 0.5 * th;
    small   = th < 1e-8;
    th_safe = th; th_safe(small) = 1.0;
    sc      = (sin(half_th) ./ th_safe) * dt;
    sc(small) = 0.5 * dt;

    dq1 = wx .* sc;
    dq2 = wy .* sc;
    dq3 = wz .* sc;
    dq4 = cos(half_th);

    nq1 = q4.*dq1 + q1.*dq4 + q2.*dq3 - q3.*dq2;
    nq2 = q4.*dq2 - q1.*dq3 + q2.*dq4 + q3.*dq1;
    nq3 = q4.*dq3 + q1.*dq2 - q2.*dq1 + q3.*dq4;
    nq4 = q4.*dq4 - q1.*dq1 - q2.*dq2 - q3.*dq3;
    qn  = sqrt(nq1.^2 + nq2.^2 + nq3.^2 + nq4.^2);

    g = ukf_compute_local_gravity(lat, alt);

    d_lat =  vN ./ (R_lat + alt);
    d_lon =  vE ./ ((R_lon + alt) .* cL);
    d_alt = -vD;

    dvN = -(vE ./ ((R_lon + alt) .* cL) + 2*we) .* vE .* sL + (vN .* vD) ./ (R_lat + alt) + aN;
    dvE =  (vE ./ ((R_lon + alt) .* cL) + 2*we) .* vN .* sL + (vE .* vD) ./ (R_lon + alt) + 2*we .* vD .* cL + aE;
    dvD = -(vE.^2 ./ (R_lon + alt)) - (vN.^2 ./ (R_lat + alt)) - 2*we .* vE .* cL + g + aD;

    Y         = X;
    Y(1, :)   = nq1 ./ qn;
    Y(2, :)   = nq2 ./ qn;
    Y(3, :)   = nq3 ./ qn;
    Y(4, :)   = nq4 ./ qn;
    Y(5, :)   = lat + d_lat * dt;
    Y(6, :)   = lon + d_lon * dt;
    Y(7, :)   = alt + d_alt * dt;
    Y(8, :)   = vN  + dvN   * dt;
    Y(9, :)   = vE  + dvE   * dt;
    Y(10, :)  = vD  + dvD   * dt;
    % Biases (11:16) modeled as random walk (mean constant over dt)
end

function y = ukf_boxplus(x, dx)
    y       = x;
    qp      = ukf_qmult(x(1:4), ukf_rotvec2quat(dx(1:3)));
    y(1:4)  = qp / norm(qp);
    y(5:16) = x(5:16) + dx(4:15);
end

function dx = ukf_boxminus(x, x_ref)
    dx       = zeros(15, 1);
    dx(1:3)  = ukf_quat2rotvec(ukf_qmult(ukf_qconj(x_ref(1:4)), x(1:4)));
    dx(4:15) = x(5:16) - x_ref(5:16);
end

function r = ukf_qmult(p, q)
    r = [ p(4)*q(1) + p(1)*q(4) + p(2)*q(3) - p(3)*q(2);
          p(4)*q(2) - p(1)*q(3) + p(2)*q(4) + p(3)*q(1);
          p(4)*q(3) + p(1)*q(2) - p(2)*q(1) + p(3)*q(4);
          p(4)*q(4) - p(1)*q(1) - p(2)*q(2) - p(3)*q(3) ];
end

function qc = ukf_qconj(q)
    qc = [-q(1); -q(2); -q(3); q(4)];
end

function q = ukf_rotvec2quat(da)
    th = norm(da);
    if th < 1e-8
        q = [0.5 * da(:); 1.0];
        q = q / norm(q);
    else
        s = sin(0.5 * th) / th;
        q = [da(1)*s; da(2)*s; da(3)*s; cos(0.5 * th)];
    end
end

function da = ukf_quat2rotvec(dq)
    if dq(4) < 0
        dq = -dq;
    end
    vn = norm(dq(1:3));
    if vn < 1e-8
        da = 2.0 * dq(1:3);
    else
        th = 2.0 * atan2(vn, dq(4));
        da = (th / vn) * dq(1:3);
    end
end

function q = ukf_euler2quat(e)
    roll = e(1); pitch = e(2); yaw = e(3);
    cy = cos(yaw/2);   sy = sin(yaw/2);
    cp = cos(pitch/2); sp = sin(pitch/2);
    cr = cos(roll/2);  sr = sin(roll/2);

    q4 = cr*cp*cy + sr*sp*sy;
    q1 = sr*cp*cy - cr*sp*sy;
    q2 = cr*sp*cy + sr*cp*sy;
    q3 = cr*cp*sy - sr*sp*cy;

    q = [q1; q2; q3; q4];
    q = q / norm(q);
end

function euler = ukf_quat2euler(q)
    q1 = q(1); q2 = q(2); q3 = q(3); q4 = q(4);
    sinp    = max(-1, min(1, -2 * (q1*q3 - q2*q4)));
    pitch   = asin(sinp);
    roll    = atan2(2*(q2*q3 + q1*q4), -q1^2 - q2^2 + q3^2 + q4^2);
    yaw_raw = atan2(2*(q1*q2 + q3*q4),  q1^2 - q2^2 - q3^2 + q4^2);
    yaw     = ukf_wrapToPi(yaw_raw);
    euler   = rad2deg([roll; pitch; yaw]);
end

function [N, E, D] = ukf_latlonalt_to_ned(lat, lon, alt, lat0, lon0, h0)
    a  = 6378137.0;
    f  = 1/298.257223563;
    e2 = 2*f - f^2;

    N_phi = a ./ sqrt(1 - e2 * sin(lat).^2);
    X = (N_phi + alt) .* cos(lat) .* cos(lon);
    Y = (N_phi + alt) .* cos(lat) .* sin(lon);
    Z = (N_phi * (1 - e2) + alt) .* sin(lat);

    N_phi0 = a / sqrt(1 - e2 * sin(lat0)^2);
    X0 = (N_phi0 + h0) * cos(lat0) * cos(lon0);
    Y0 = (N_phi0 + h0) * cos(lat0) * sin(lon0);
    Z0 = (N_phi0 * (1 - e2) + h0) * sin(lat0);

    dX = X - X0; dY = Y - Y0; dZ = Z - Z0;

    R = [ -sin(lat0)*cos(lon0), -sin(lat0)*sin(lon0),  cos(lat0);
          -sin(lon0),            cos(lon0),            0;
          -cos(lat0)*cos(lon0), -cos(lat0)*sin(lon0), -sin(lat0)];

    ned = R * [dX(:)'; dY(:)'; dZ(:)'];
    N = ned(1,:)'; E = ned(2,:)'; D = ned(3,:)';
end

function ang = ukf_wrapToPi(ang)
    ang = mod(ang + pi, 2*pi) - pi;
end

function ang = ukf_wrapTo180(ang)
    ang = mod(ang + 180, 360) - 180;
end

