%% Laya: equations of motion and open-loop plants  (STARTER)
% Oh B-Rudder (MAE 3260). The setup is done; every TODO is yours to do.
% Skills this section shows: ODEs, Laplace transforms, transfer functions,
% pole/zero analysis, open-loop step and frequency response, parameter
% estimation. Checklist: TEAM_GUIDE.md. Numbers: p = params() only.
%
% Run section by section (Ctrl+Enter). Save figures with
%   save_fig(gcf, figdir, 'NN_short_name')

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('Cannot find %s. Download the whole repo and run from its folder.', shared_dir);
end
addpath(shared_dir);
[p, figdir] = setup_section(mfilename('fullpath'));
s = tf('s');
fprintf('m = %.0f kg, d = %.1f N*s/m, K = %.2f 1/s, T = %.2f s\n', ...
        p.m, p.d, p.K_yaw, p.T_yaw);

%% 1. Equations of motion
% Free-body diagrams: see figures/ (surge = side view, yaw = top view).
%
% SURGE (thrust F -> position x). Newton's 2nd law, forward positive:
%   m*x'' = F - d*x'      ->   m*x'' + d*x' = F
%   m  = mass [kg], d = linear drag coefficient [N*s/m]
%   F  = thrust [N], x = position [m], x' = velocity [m/s]
%   Drag opposes motion and is assumed linear in speed.
%
% YAW (rudder delta -> heading psi). Rotational Newton's 2nd law:
%   Iz*r' = N_delta*delta - N_r*r,   with r = psi' (turn rate [rad/s])
%   Divide by N_r:  T*r' + r = K*delta   (first-order Nomoto model)
%   T = Iz/N_r [s] (time constant), K = N_delta/N_r [1/s] (gain)
%   delta = rudder angle [rad], psi = heading [rad]
%   Damping moment N_r*r always opposes the turn rate.

%% 2. Transfer functions
% TODO: Laplace-transform each ODE (zero initial conditions) and type the
% results using s, p.m, p.d, p.K_yaw, p.T_yaw.
G_x   = 1/(p.m*s^2 + p.d*s); % X(s)/F(s) [m/N]
G_v   = 1/(p.m*s + p.d); V(s)/F(s) [(m/s)/N]
G_psi = p.K_yaw/(s*(p.T_yaw*s + 1));

%% 3. Poles and zeros
% TODO: pole(), zero() and pzmap() for each. Explain the pole at s = 0
% and what the other pole's location means physically.

%% 4. Open-loop step response
% TODO: step() of the velocity TF for a realistic thrust (try p.F_max).
% Mark the final speed and the time constant on the plot, and compare
% them with what you get by hand from the TF.

%% 5. Bode plots
% TODO: bode() of each plant over a sensible frequency range. Mark the
% corner frequency and say what the slopes mean.

%% 6. Parameter estimation write-up
% TODO: in your report section, explain where each number in params.m
% came from (the group parameter sheet has the sources and assumptions).
