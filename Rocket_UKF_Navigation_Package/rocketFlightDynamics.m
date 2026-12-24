function out = rocketFlightDynamics(P)
%ROCKETFLIGHTDYNAMICS  Pure-MATLAB version of Rocket_Flight_Dynamic_Simulink_Model2.slx
%
%   out = rocketFlightDynamics()    reads the model's workspace variables
%                                   (Thrust_Engine, Mr_f, Dr, Lat_init, ...)
%                                   from the CALLING workspace, exactly as the
%                                   Simulink model read them from the base workspace.
%   out = rocketFlightDynamics(P)   same, but variables are fields of struct P.
%
%   One call = one 0.1 s segment of the model: adaptive Runge-Kutta 4(5) (ode45)
%   discretized over [T_start_simulation, T_stop_simulation] and sampled at steps
%   of T_step_simulation, stopping early when altitude <= -1 m (the model's Stop
%   Simulation block).
%
%   Block -> code map
%     6DOF ECEF (Quaternion), Custom Variable Mass ... dynamics()
%     Aerodynamic Forces ........................... aeroModel() + rocketAeroTables.m (+ lookups)
%     Newtonian Gravity (Zonal Harmonic, degree 4) ... gravityZonal()
%     Estimate Center of Gravity / Inertia Tensor ..... linear interpolation in mass (setup)
%     MATLAB Function (M_curr = M_prev - m_dot*t_step) . setup
%     Non-Standard Day 210C atmosphere ................ atmosnonstd()
%
%   NOTE (atmosphere): the supplied .slx is configured for MIL-STD-210C,
%   Profile / High temperature / 1% / 5 km. The default helper calls
%   atmosnonstd with those settings and therefore requires Aerospace Toolbox.
%   If it is unavailable, pass P.atmosFcn = @(h) [T,a,Pstat,rho] (outputs
%   temperature [K], speed of sound [m/s], static pressure [Pa], density
%   [kg/m^3]) from an atmosphere implementation you trust. The included
%   coesa1976 helper is a different atmosphere and is not the default.
%
%   Optional fields of P:  wind_body (default [0;-5;0], the model's constant),
%                          atmosFcn, x0 (13x1 full state to continue a previous run,
%                          see out.xEnd), RelTol (default 1e-6), AbsTol (default 1e-8).
%
%   Outputs (rows = time samples), named after the model's To-Workspace blocks:
%     time, Position_ECEF, Velocity_ECEF, Velocity_BF, Lattitude, Longitude [deg],
%     Altitude [m], Roll_Pitch_Yaw [rad], Roll_Pitch_Yaw_Rate (about NED, body axes),
%     Angular_Rate_BF_ECI, Angular_Acceleration, Acceleration_Body_Frame,
%     Current_Rocket_Mass, Atmospheric_Pressure, F_Body
%     plus Alpha, Beta, Mach, Dynamic_Pressure, Centre_of_Gravity, Gravity_Body, xEnd.
%
%   Use timeseries(out.Velocity_BF, out.time) if downstream code expects timeseries.

    % ------------------------------------------------------------------
    % 1. Parameters
    % ------------------------------------------------------------------
    if nargin < 1
        names = {'T_start_simulation','T_stop_simulation','T_step_simulation', ...
                 'Lat_init','Long_init','Alt_init','U_init','V_init','W_init', ...
                 'Roll_init','Pitch_init','Yaw_init', ...
                 'Roll_rate_init','Pitch_rate_init','Yaw_rate_init', ...
                 'Thrust_Engine','Mass_Flow_Rate','Rocket_Mass_Prev','Thrust_update_rate', ...
                 'RCS_Moment','TVC_Moment','Mr_f','Mr_e', ...
                 'cg_x','cg_y','cg_z','cg_x_e','cg_y_e','cg_z_e', ...
                 'Ixx_f','Iyy_f','Izz_f','Ixx_e','Iyy_e','Izz_e','Dr'};
        P = struct();
        for k = 1:numel(names)
            try
                P.(names{k}) = evalin('caller', names{k});
            catch
                error('rocketFlightDynamics:missingVariable', ...
                      'Variable "%s" was not found in the calling workspace.', names{k});
            end
        end
    end
    if ~isfield(P, 'wind_body') || isempty(P.wind_body), P.wind_body = [0; -5; 0]; end
    if ~isfield(P, 'atmosFcn')  || isempty(P.atmosFcn),  P.atmosFcn  = @atmosphere210cProfile; end
    if ~isfield(P, 'RelTol')    || isempty(P.RelTol),    P.RelTol    = 1e-6; end
    if ~isfield(P, 'AbsTol')    || isempty(P.AbsTol),    P.AbsTol    = 1e-8; end
    P.wind_body = P.wind_body(:);

    c = struct();
    c.P      = P;
    if isfield(P, 'AERO') && isfield(P.AERO, 'data')
        c.tbl = P.AERO.data;
    else
        [c.tbl, ~] = rocketAeroTables();
    end
    c.Thrust = col3(P.Thrust_Engine, 'Thrust_Engine');
    c.RCS    = col3(P.RCS_Moment,    'RCS_Moment');
    c.TVC    = col3(P.TVC_Moment,    'TVC_Moment');

    % WGS84 / Earth constants (6DOF block) and zonal gravity constants (gravity block)
    c.a_e  = 6378137;  c.f_e = 1/298.257223563;  c.e2 = c.f_e*(2 - c.f_e);
    c.Om_e = [0; 0; 7292115e-11];
    c.GM   = 398600441500000;  c.Rg = 6378136.3;
    c.Jn   = [1.0826269e-03, -2.5323000e-06, -1.6204000e-06];      % J2 J3 J4

    % ------------------------------------------------------------------
    % 2. Quantities that are constant for the whole 0.1 s segment
    % ------------------------------------------------------------------
    c.M_prev = P.Rocket_Mass_Prev;                                  % mass fed to the 6DOF block
    c.M_curr = P.Rocket_Mass_Prev - P.Mass_Flow_Rate*P.Thrust_update_rate; % exact MATLAB Function block: M_prev - mdot*t_step

    k_m  = (c.M_curr - P.Mr_e)/(P.Mr_f - P.Mr_e);                   % Estimate CG / Inertia (linear in mass)
    dk   = P.Mass_Flow_Rate/(P.Mr_f - P.Mr_e);                      % uses Mass_Flow_Rate as dm/dt, as the model does
    cg_f = [P.cg_x;   P.cg_y;   P.cg_z];
    cg_e = [P.cg_x_e; P.cg_y_e; P.cg_z_e];
    I_f  = diag([P.Ixx_f, P.Iyy_f, P.Izz_f]);
    I_e  = diag([P.Ixx_e, P.Iyy_e, P.Izz_e]);
    c.cg = cg_e + (cg_f - cg_e)*k_m;
    c.I  = I_e  + (I_f  - I_e )*k_m;
    c.dI = (I_f - I_e)*dk;

    % ------------------------------------------------------------------
    % 3. Initial state  x = [Xecef(3); Vbody(3); quaternion ECEF->body(4); w body/ECI in body(3)]
    % ------------------------------------------------------------------
    if isfield(P, 'x0') && ~isempty(P.x0)
        x = P.x0(:);
    else
        d2r  = pi/180;
        lat0 = P.Lat_init*d2r;  lon0 = P.Long_init*d2r;
        r0   = geod2ecefLocal(lat0, lon0, P.Alt_init, c.a_e, c.e2);
        Cne0 = dcmEcefToNed(lat0, lon0);
        Cbn0 = eulerToDcm(P.Roll_init*d2r, P.Pitch_init*d2r, P.Yaw_init*d2r);   % NED -> body
        q0   = dcm2quatLocal(Cbn0*Cne0);
        Vb0  = [P.U_init; P.V_init; P.W_init];
        w_en = transportRate(lat0, P.Alt_init, Cbn0.'*Vb0, c.a_e, c.e2);
        pm0  = [P.Roll_rate_init; P.Pitch_rate_init; P.Yaw_rate_init];          % taken as rates relative to NED
        w0   = pm0 + Cbn0*(w_en + Cne0*c.Om_e);
        x    = [r0; Vb0; q0; w0];
    end

    nq0 = norm(x(7:10));
    if isfinite(nq0) && nq0 > 0, x(7:10) = x(7:10)/nq0; end

    % ------------------------------------------------------------------
    % 4. Discretized ode45 integration over the 0.1 s segment [t0, tf]
    % ------------------------------------------------------------------
    t0 = P.T_start_simulation;  tf = P.T_stop_simulation;  h = P.T_step_simulation;
    nSteps = round((tf - t0)/h);
    N = nSteps + 1;
    tGrid = linspace(t0, tf, N).';
    tGrid(1) = t0;
    tGrid(end) = tf;

    f = struct('time',nan(N,1), 'Position_ECEF',nan(N,3), 'Velocity_ECEF',nan(N,3), ...
        'Velocity_BF',nan(N,3), 'Lattitude',nan(N,1), 'Longitude',nan(N,1), 'Altitude',nan(N,1), ...
        'Roll_Pitch_Yaw',nan(N,3), 'Roll_Pitch_Yaw_Rate',nan(N,3), 'Angular_Rate_BF_ECI',nan(N,3), ...
        'Angular_Acceleration',nan(N,3), 'Acceleration_Body_Frame',nan(N,3), ...
        'Current_Rocket_Mass',nan(N,1), 'Atmospheric_Pressure',nan(N,1), 'F_Body',nan(N,3), ...
        'Alpha',nan(N,1), 'Beta',nan(N,1), 'Mach',nan(N,1), 'Dynamic_Pressure',nan(N,1), ...
        'Centre_of_Gravity',nan(N,3), 'Gravity_Body',nan(N,3), ...
        'Aero_Damping_Moment_Body_Nm',nan(N,3), ... % rate-dependent part of aero moment
        'DCM_be',nan(N,9), ... % NED -> body, used for local Euler outputs
        'Air_Density_kgm3',nan(N,1), 'Xcp_minus_Xcg_m',nan(N,1), ...
        'Aero_Force_Body_N',nan(N,3), 'Aero_Moment_Body_Nm',nan(N,3), ...
        'Total_Force_Body_N',nan(N,3), 'Total_Moment_Body_Nm',nan(N,3), ...
        'Gravity_Force_Body_N',nan(N,3), 'CG_Body_m',nan(N,3), ...
        'Inertia_Tensor',nan(N,9), 'DCM_bf',nan(N,9));

    [~, d0] = dynamics(x, c);
    if (d0.alt + 1) <= 0 || any(~isfinite(x))
        tEval = t0;
        xEval = x.';
        hitGround = true;
    else
        opts = odeset('RelTol', P.RelTol, ...
                      'AbsTol', P.AbsTol, ...
                      'Events', @(t, y) groundImpactEvent(t, y, c));

        [tOut, xOut, te, ye, ie] = ode45(@(t, y) dynamics(y, c), tGrid, x, opts);
        hitGround = ~isempty(ie);

        if hitGround && size(xOut, 1) >= N
            % Ensure nLog < N when ground impact occurs inside the segment
            % so the driver's early-termination impact check triggers.
            tEval = [tOut(1:N-2); te(end)];
            xEval = [xOut(1:N-2, :); ye(end, :)];
        else
            tEval = tOut;
            xEval = xOut;
        end
    end

    % ------------------------------------------------------------------
    % 5. Populate output arrays at each sample point
    % ------------------------------------------------------------------
    nLog = 0;
    for k = 1:size(xEval, 1)
        xk = xEval(k, :).';
        nq = norm(xk(7:10));
        if isfinite(nq) && nq > 0
            xk(7:10) = xk(7:10)/nq;
        end

        [~, d] = dynamics(xk, c);

        nLog = nLog + 1;
        f.time(nLog)                        = tEval(k);
        f.Position_ECEF(nLog,:)             = xk(1:3).';
        f.Velocity_ECEF(nLog,:)             = d.Ve.';
        f.Velocity_BF(nLog,:)               = xk(4:6).';
        f.Lattitude(nLog)                   = d.lat_deg;
        f.Longitude(nLog)                   = d.lon_deg;
        f.Altitude(nLog)                    = d.alt;
        f.Roll_Pitch_Yaw(nLog,:)            = d.eul.';
        f.Roll_Pitch_Yaw_Rate(nLog,:)       = d.w_rel.';
        f.Angular_Rate_BF_ECI(nLog,:)       = xk(11:13).';
        f.Angular_Acceleration(nLog,:)      = d.wdot.';
        f.Acceleration_Body_Frame(nLog,:)   = d.Ab.';
        f.Current_Rocket_Mass(nLog)         = c.M_curr;
        f.Atmospheric_Pressure(nLog)        = d.Pstat;
        f.F_Body(nLog,:)                    = d.Fb.';
        f.Alpha(nLog) = d.alpha;  f.Beta(nLog) = d.beta;  f.Mach(nLog) = d.mach;
        f.Dynamic_Pressure(nLog)            = d.qdyn;
        f.Centre_of_Gravity(nLog,:)         = c.cg.';
        f.Gravity_Body(nLog,:)              = d.g_b.';
        f.Aero_Damping_Moment_Body_Nm(nLog,:) = d.Mdamp.';
        f.Air_Density_kgm3(nLog)            = d.rho;
        f.Xcp_minus_Xcg_m(nLog)             = d.dXcp;
        f.Aero_Force_Body_N(nLog,:)         = d.Faero.';
        f.Aero_Moment_Body_Nm(nLog,:)       = d.Maero.';
        f.Total_Force_Body_N(nLog,:)        = d.Fb.';
        f.Total_Moment_Body_Nm(nLog,:)      = d.Mb.';
        f.Gravity_Force_Body_N(nLog,:)      = d.Fg.';
        f.CG_Body_m(nLog,:)                 = c.cg.';
        f.Inertia_Tensor(nLog,:)            = reshape(c.I,1,9);
        f.DCM_bf(nLog,:)                    = reshape(d.Cbf,1,9); % ECEF/fixed frame -> body
        f.DCM_be(nLog,:)                    = reshape(d.Cbn,1,9); % NED -> body

        x = xk;
        if (d.alt + 1) <= 0 || (hitGround && k == size(xEval, 1))
            break;
        end
        if any(~isfinite(xk))
            warning('rocketFlightDynamics:nonFinite', 'State became non-finite at t = %g s; stopping.', tEval(k));
            break;
        end
    end

    flds = fieldnames(f);
    for i = 1:numel(flds)
        out.(flds{i}) = f.(flds{i})(1:nLog, :);
    end
    out.xEnd = x;
end

% ======================================================================
%  ode45 Event Function: Stop when altitude <= -1 m
% ======================================================================
function [value, isterminal, direction] = groundImpactEvent(~, x, c)
    if any(~isfinite(x))
        value = 0;
        isterminal = 1;
        direction = 0;
        return;
    end
    [~, ~, alt] = ecef2geodLocal(x(1:3), c.a_e, c.e2);
    value      = alt + 1;   % "Simulator Stop Condition": stop when altitude <= -1 m
    isterminal = 1;
    direction  = -1;
end

% ======================================================================
%  6DOF ECEF (Quaternion), custom variable mass  +  gravity + aero + outputs
% ======================================================================
function [xd, d] = dynamics(x, c)
    r  = x(1:3);   Vb = x(4:6);   q = x(7:10);   w = x(11:13);
    C  = quat2dcmLocal(q);                                   % ECEF -> body
    [lat, lon, alt] = ecef2geodLocal(r, c.a_e, c.e2);

    % Newtonian gravity: zonal harmonics in ECEF, rotated to body, times current mass
    g_b = C*gravityZonal(r, c.GM, c.Rg, c.Jn);

    % Aerodynamic force / moment in body axes
    [Faero, Maero, ad] = aeroModel(alt, Vb, w, c.cg, c.P, c.tbl);

    Fg = c.M_curr*g_b;
    Fb = c.Thrust + Faero + Fg;                              % thrust + aero + gravity
    Mb = c.RCS    + Maero + c.TVC;                           % commanded/RCS + aero + TVC

    % Equations of motion (rotating Earth, body-axes velocity, quaternion attitude)
    Om_b = C*c.Om_e;                                         % Earth rate in body axes
    Vbd  = Fb/c.M_prev - cross(w + Om_b, Vb) - cross(Om_b, cross(Om_b, C*r));
    rd   = C.'*Vb;
    wbe  = w - Om_b;                                         % body rate relative to ECEF
    qd   = [-0.5*(q(2:4).'*wbe); 0.5*(q(1)*wbe + cross(q(2:4), wbe))];
    wd   = c.I \ (Mb - cross(w, c.I*w) - c.dI*w);
    xd   = [rd; Vbd; qd; wd];

    if nargout > 1
        Cne  = dcmEcefToNed(lat, lon);
        Cbn  = C*Cne.';
        w_en = transportRate(lat, alt, Cbn.'*Vb, c.a_e, c.e2);
        d.Ve      = rd;
        d.lat_deg = lat*180/pi;
        d.lon_deg = lon*180/pi;
        d.alt     = alt;
        d.eul     = dcmToEuler(Cbn);
        d.w_rel   = w - Cbn*(w_en + Cne*c.Om_e);             % body rate about NED, body axes
        d.wdot    = wd;
        d.Ab      = Vbd;                                      % A_bb / body-axis velocity-state derivative from the 6DOF block
        d.Fb      = Fb;       d.Mb = Mb;       d.Fg = Fg;
        d.Faero   = Faero;    d.Maero = Maero;  d.g_b = g_b;
        d.Mdamp   = ad.Mdamp;
        d.Cbn     = Cbn;
        d.Cbf     = C;
        d.Pstat   = ad.Pstat; d.rho = ad.rho; d.dXcp = ad.dXcp;
        d.alpha   = ad.alpha; d.beta = ad.beta;
        d.mach    = ad.mach;  d.qdyn = ad.qdyn;
    else
        d = [];
    end
end

% ======================================================================
%  Aerodynamic Forces subsystem
% ======================================================================
function [F, M, d] = aeroModel(alt, Vb, w, cg, P, tbl)
    Vair = Vb - P.wind_body;                                 % relative air velocity, body axes
    V    = norm(Vair);
    [~, a, Pstat, rho] = P.atmosFcn(alt);

    alpha = atan2(Vair(3), Vair(1));                         % incidence
    if V > 0
        beta = asin(max(-1, min(1, Vair(2)/V)));             % sideslip
    else
        beta = 0;
    end
    mach = V/a;
    qdyn = 0.5*rho*V^2;
    aT   = hypot(alpha, beta);                               % "Total incidence"

    Abp = tbl.alpha_bp;  Mbp = tbl.mach_bp;
    Ca    = lookup2(Abp, Mbp, tbl.Ca,   aT,    mach);
    Cl0   = lookup2(Abp, Mbp, tbl.Cl,   aT,    mach);
    Cn_   = lookup2(Abp, Mbp, tbl.Cn,   alpha, mach);           % normal-force table (called "Cn" in the model)
    Cm0   = lookup2(Abp, Mbp, tbl.Cm,   alpha, mach);
    Cs    = lookup2(Abp, Mbp, tbl.Cs,   beta,  mach);
    Cyaw  = lookup2(Abp, Mbp, tbl.Cyaw, beta,  mach);           % "Cm1" table (all zeros)
    Clp   = lookup1(tbl.Clp_bp, tbl.Clp, mach);
    Cmq   = lookup1(tbl.Cmq_bp, tbl.Cmq, mach);

    twoV  = 2*max(V, 1);
    pcap  = w(1)*P.Dr/twoV;                                  % non-dimensional roll rate
    qcap  = w(2)*P.Dr/twoV;                                  % non-dimensional pitch rate
    if isfield(P,'externalDamping') && P.externalDamping
        % Optional legacy mode: the driver adds damping through RCS_Moment.
        % Do not also apply embedded Clp/Cmq terms here.
        Cl = Cl0; Cm = Cm0;
        Mdamp = zeros(3,1);
    else
        Cl = Cl0 + Clp*pcap;
        Cm = Cm0 + Cmq*qcap;
        % Rate-dependent part of the moment, separated for truthful logging.
        % The source model supplies Clp and Cmq + Cmalpha_dot; there is no Cnr table.
        Mdamp = qdyn*(0.25*pi*P.Dr^2) * [P.Dr*Clp*pcap; P.Dr*Cmq*qcap; 0];
    end

    % MATLAB Function block: [C_A; C_S; -C_N; Cl; Cm; Cn]
    coef = [Ca; Cs; -Cn_; Cl; Cm; Cyaw];

    % Aerodynamic Forces and Moments block (body axes in / body axes out)
    S = 0.25*pi*P.Dr^2;  b = P.Dr;  cbar = P.Dr;
    F = qdyn*S*coef(1:3);
    M = qdyn*S*[b*coef(4); cbar*coef(5); b*coef(6)];
    dXcp = lookup2(Abp, Mbp, tbl.dXcp, aT, mach);  % Xcp - Xcg [m]
    % Match the supplied .slx Cp MATLAB Function: Cp = Cg. The dXcp lookup is
    % logged as a diagnostic only; do NOT add a force moment arm here. The Cm
    % table already feeds the aerodynamic moment subsystem as modelled.

    d = struct('Pstat',Pstat, 'rho',rho, 'alpha',alpha, 'beta',beta, ...
               'mach',mach, 'qdyn',qdyn, 'dXcp',dXcp, 'Mdamp',Mdamp);
end

% Aerodynamic coefficients are supplied by rocketAeroTables.m.

function y = lookup2(bp1, bp2, T, x1, x2)
%   Linear interpolation, inputs clipped to the breakpoint range (Simulink "Clip").
    if isnan(x1) || isnan(x2), y = NaN; return; end
    x1 = min(max(x1, bp1(1)), bp1(end));
    x2 = min(max(x2, bp2(1)), bp2(end));
    i = find(bp1 <= x1, 1, 'last');  if i >= numel(bp1), i = numel(bp1) - 1; end
    j = find(bp2 <= x2, 1, 'last');  if j >= numel(bp2), j = numel(bp2) - 1; end
    s = (x1 - bp1(i))/(bp1(i+1) - bp1(i));
    u = (x2 - bp2(j))/(bp2(j+1) - bp2(j));
    y = (1-s)*(1-u)*T(i,j) + s*(1-u)*T(i+1,j) + (1-s)*u*T(i,j+1) + s*u*T(i+1,j+1);
end

function y = lookup1(bp, T, x)
    if isnan(x), y = NaN; return; end
    x = min(max(x, bp(1)), bp(end));
    i = find(bp <= x, 1, 'last');  if i >= numel(bp), i = numel(bp) - 1; end
    s = (x - bp(i))/(bp(i+1) - bp(i));
    y = (1-s)*T(i) + s*T(i+1);
end

% ======================================================================
%  Atmosphere: exact settings from the supplied Non-Standard Day 210C block
% ======================================================================
function [T, a, Pstat, rho] = atmosphere210cProfile(h)
    if exist('atmosnonstd','file') == 0 && exist('atmosnonstd','builtin') == 0
        error('rocketFlightDynamics:missingAtmosnonstd', ...
              ['The supplied .slx uses MIL-STD-210C High temperature / 1%% / 5 km. ', ...
               'The pure-MATLAB solver needs Aerospace Toolbox atmosnonstd for this profile, ', ...
               'or pass a custom P.atmosFcn.']);
    end
    [T, a, Pstat, rho] = atmosnonstd(h, 'Profile', 'High temperature', '1%', 5, 'Warning', '210c');
end

% ======================================================================
%  Optional fallback atmosphere: 1976 US Standard (not equivalent to the .slx)
% ======================================================================
function [T, a, Pstat, rho] = coesa1976(h)
    r0 = 6356766;  g0 = 9.80665;  R = 287.05287;  gam = 1.4;
    Hb = [0 11000 20000 32000 47000 51000 71000 84852];
    Lb = [-0.0065 0 0.001 0.0028 0 -0.0028 -0.002];
    Tb = [288.15 216.65 216.65 228.65 270.65 270.65 214.65];
    Pb = [101325 22632.06 5474.889 868.0187 110.9063 66.93887 3.956420];

    H = r0*h/(r0 + h);                                       % geopotential height
    if H <= Hb(end)
        i = find(Hb(1:7) <= H, 1, 'last');  if isempty(i), i = 1; end
        T = Tb(i) + Lb(i)*(H - Hb(i));
        if Lb(i) == 0
            Pstat = Pb(i)*exp(-g0*(H - Hb(i))/(R*Tb(i)));
        else
            Pstat = Pb(i)*(Tb(i)/T)^(g0/(R*Lb(i)));
        end
    else                                                     % above 84.852 km: isothermal extrapolation
        T = Tb(7) + Lb(7)*(Hb(8) - Hb(7));
        Pstat = Pb(7)*(Tb(7)/T)^(g0/(R*Lb(7)))*exp(-g0*(H - Hb(8))/(R*T));
    end
    a   = sqrt(gam*R*T);
    rho = Pstat/(R*T);
end

% ======================================================================
%  Zonal harmonic gravity (degree 4), ECEF components. Potential
%  U = GM/r*(1 - sum_n J_n (R/r)^n P_n(z/r)),  g = grad(U)
% ======================================================================
function g = gravityZonal(r, GM, Rg, Jn)
    rn = norm(r);  u = r(3)/rn;
    g  = -GM*r/rn^3;
    du = [-r(3)*r(1); -r(3)*r(2); rn^2 - r(3)^2]/rn^3;
    for n = 2:4
        cn = Jn(n-1)*Rg^n*GM;
        [Pn, dPn] = zonalLegendre(n, u);
        g = g - cn*(dPn*du*rn^(-(n+1)) - (n+1)*Pn*r/rn^(n+3));
    end
end

function [Pn, dPn] = zonalLegendre(n, u)
    switch n
        case 2, Pn = (3*u^2 - 1)/2;             dPn = 3*u;
        case 3, Pn = (5*u^3 - 3*u)/2;           dPn = (15*u^2 - 3)/2;
        case 4, Pn = (35*u^4 - 30*u^2 + 3)/8;   dPn = (140*u^3 - 60*u)/8;
    end
end

% ======================================================================
%  Frames / attitude helpers
% ======================================================================
function w_en = transportRate(lat, h, v_ned, a, e2)
    s2 = sin(lat)^2;
    N  = a/sqrt(1 - e2*s2);
    M  = a*(1 - e2)/(1 - e2*s2)^1.5;
    mudot  = v_ned(1)/(M + h);
    lamdot = v_ned(2)/((N + h)*max(abs(cos(lat)), 1e-9));
    w_en = [lamdot*cos(lat); -mudot; -lamdot*sin(lat)];
end

function r = geod2ecefLocal(lat, lon, h, a, e2)
    N = a/sqrt(1 - e2*sin(lat)^2);
    r = [(N + h)*cos(lat)*cos(lon); (N + h)*cos(lat)*sin(lon); (N*(1 - e2) + h)*sin(lat)];
end

function [lat, lon, h] = ecef2geodLocal(r, a, e2)
    lon = atan2(r(2), r(1));
    p   = hypot(r(1), r(2));
    lat = atan2(r(3), p*(1 - e2));
    for it = 1:10
        s2 = sin(lat)^2;
        N  = a/sqrt(1 - e2*s2);
        h  = p*cos(lat) + r(3)*sin(lat) - a*sqrt(1 - e2*s2);
        latNew = atan2(r(3), p*(1 - e2*N/(N + h)));
        if abs(latNew - lat) < 1e-14, lat = latNew; break; end
        lat = latNew;
    end
    s2 = sin(lat)^2;
    h  = p*cos(lat) + r(3)*sin(lat) - a*sqrt(1 - e2*s2);
end

function C = dcmEcefToNed(lat, lon)
    sl = sin(lat); cl = cos(lat); so = sin(lon); co = cos(lon);
    C = [-sl*co, -sl*so,  cl;
         -so,     co,     0;
         -cl*co, -cl*so, -sl];
end

function C = eulerToDcm(phi, th, psi)
    cp = cos(phi); sp = sin(phi); ct = cos(th); st = sin(th); cs = cos(psi); ss = sin(psi);
    C = [ct*cs,            ct*ss,            -st;
         sp*st*cs - cp*ss, sp*st*ss + cp*cs,  sp*ct;
         cp*st*cs + sp*ss, cp*st*ss - sp*cs,  cp*ct];
end

function e = dcmToEuler(C)
    e = [atan2(C(2,3), C(3,3)); -asin(max(-1, min(1, C(1,3)))); atan2(C(1,2), C(1,1))];
end

function C = quat2dcmLocal(q)
    nq = norm(q);
    if isfinite(nq) && nq > 0, q = q/nq; end
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    C = [1 - 2*(q2^2 + q3^2),  2*(q1*q2 + q0*q3),  2*(q1*q3 - q0*q2);
         2*(q1*q2 - q0*q3),    1 - 2*(q1^2 + q3^2), 2*(q2*q3 + q0*q1);
         2*(q1*q3 + q0*q2),    2*(q2*q3 - q0*q1),  1 - 2*(q1^2 + q2^2)];
end

function q = dcm2quatLocal(C)
    tr = C(1,1) + C(2,2) + C(3,3);
    if tr > 0
        s = 2*sqrt(1 + tr);
        q = [s/4; (C(2,3) - C(3,2))/s; (C(3,1) - C(1,3))/s; (C(1,2) - C(2,1))/s];
    elseif C(1,1) >= C(2,2) && C(1,1) >= C(3,3)
        s = 2*sqrt(1 + C(1,1) - C(2,2) - C(3,3));
        q = [(C(2,3) - C(3,2))/s; s/4; (C(1,2) + C(2,1))/s; (C(3,1) + C(1,3))/s];
    elseif C(2,2) >= C(3,3)
        s = 2*sqrt(1 + C(2,2) - C(1,1) - C(3,3));
        q = [(C(3,1) - C(1,3))/s; (C(1,2) + C(2,1))/s; s/4; (C(2,3) + C(3,2))/s];
    else
        s = 2*sqrt(1 + C(3,3) - C(1,1) - C(2,2));
        q = [(C(1,2) - C(2,1))/s; (C(3,1) + C(1,3))/s; (C(2,3) + C(3,2))/s; s/4];
    end
    if q(1) < 0, q = -q; end
    q = q/norm(q);
end

function v = col3(v, name)
    v = v(:);
    if numel(v) ~= 3
        error('rocketFlightDynamics:badSize', '%s must have 3 elements (body-frame vector).', name);
    end
end
