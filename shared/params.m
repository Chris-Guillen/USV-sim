function p = params()
%PARAMS  Shared GARC boat parameters for every section of the project.
%   p = params() returns a struct. EVERY script in the repo should call this
%   instead of typing numbers, so all four sections use identical values.
%   Derivations and sources: see the group parameter sheet.

%% Published specs (BlackSea / Militarnyi / AutoNocion)
p.L      = 4.8;      % length [m]
p.B      = 1.75;     % beam [m]
p.m      = 2177;     % full-load displacement [kg]  (4,800 lb)
p.P      = 149e3;    % engine power [W]             (200 hp)
p.v_max  = 20.6;     % top speed [m/s]              (40 kn)
p.v_cru  = 11.3;     % cruise speed [m/s]           (~41 km/h)

%% Estimated: position (surge) model   m*x'' = -d*x' + F + F_dist
p.eta    = 0.5;                  % assumed overall propulsive efficiency [-]
p.F_max  = p.eta*p.P/p.v_max;    % thrust limit [N]  (~3.6 kN)
p.d      = p.F_max/p.v_max;      % linear drag coefficient [N*s/m]  (~175)
p.F_dist = 200;                  % baseline disturbance step (wind + current) [N]

%% Estimated: heading (yaw) model, first-order Nomoto   T*r' + r = K*delta
% NOTATION: the report and all figure text use
%   heading angle  theta      (was psi)      yaw rate  theta_dot  (was r)
%   rudder angle   psi        (was delta)
% Code names are unchanged: delta_max / delta_rate below are rudder limits
% (psi in the report), and scripts still use psi / r / delta as variables.
% So in code "psi" means heading, but on figures \psi means the rudder.
p.Iz        = p.m*(p.L^2 + p.B^2)/12;  % yaw inertia, uniform box [kg*m^2]
p.K_yaw     = 1.5;                      % Nomoto gain [1/s]
p.T_yaw     = 1.5;                      % Nomoto time constant [s]
p.delta_max = deg2rad(30);              % steering limit [rad]
p.delta_rate = deg2rad(10);             % steering rate limit [rad/s] (ASSUMED, check vs GARC steering)

%% Estimated: sway (sideways) model for the 3-DOF planar model   m*v' = -d_v*v + Y_delta*delta + F_y
% ASSUMED values, check: no published sway data for GARC.
p.draft   = 0.4;                                  % hull draft [m] (assumed)
p.d_v     = 1025*1.0*(p.L*p.draft)*0.5;           % sway drag [N*s/m]: rho*Cd*A_side*v_ref, Cd = 1, v_ref = 0.5 m/s (~980)
end
