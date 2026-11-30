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
% TODO: write your free-body diagrams (paper/tablet is fine) and the two
% ODEs here as comments: one for surge (thrust F -> position x), one for
% yaw (rudder delta -> heading psi).

%% 2. Transfer functions
% TODO: Laplace-transform each ODE (zero initial conditions) and type the
% results using s, p.m, p.d, p.K_yaw, p.T_yaw.
G_x   = [];   % X(s)/F(s)
G_v   = [];   % V(s)/F(s)  (velocity, useful for the step response)
G_psi = [];   % Psi(s)/delta(s)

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
