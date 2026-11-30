%% Andy: heading control block diagrams  (STARTER)
% Oh B-Rudder (MAE 3260). The setup is done; every TODO is yours to do.
% Skills this section shows: block diagrams, closed-loop transfer
% functions, disturbance rejection, sensor filtering.
% Checklist: TEAM_GUIDE.md. Numbers: p = params() only.
%
% Useful MATLAB: feedback(G, H), series(), step(), lsim(), stepinfo()
% (MATLAB) or step_metrics() (works in Octave too), margin().

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('Cannot find %s. Download the whole repo and run from its folder.', shared_dir);
end
addpath(shared_dir);
[p, figdir] = setup_section(mfilename('fullpath'));
s = tf('s');

%% 1. Plant: rudder -> heading
% TODO: use the heading TF from Laya's section (first-order Nomoto model
% with p.K_yaw and p.T_yaw). Type it here so this script runs on its own.
G_psi = [];

%% 2. Open-loop block diagram and response
% TODO: draw the open-loop diagram (rudder command -> yaw dynamics ->
% heading). Plot the heading response to a small step of rudder. What
% happens to the heading over time, and why?

%% 3. Closed loop with a heading controller
% TODO: pick a controller C(s) (PD or PID) and gains, with a reason.
% Draw the closed-loop diagram, derive Psi/Psi_ref by block-diagram
% algebra, then check it against feedback() here.
C = [];

%% 4. Disturbance input
% TODO: add a disturbance (gust yaw moment or current) to your diagram.
% Derive Psi/Disturbance by hand and check it numerically.

%% 5. Sensor filter on the compass
% TODO: add H(s) = 1/(tau_f*s + 1) in the feedback path. Try several
% tau_f values and show the trade-off between noise rejection and added
% lag (overshoot, phase margin). Fill in your own list of values.
tau_f_values = [];
for tau_f = tau_f_values
  % TODO
end

%% 6. Rudder limit check
% TODO: plot the rudder command for your design and compare its peak
% with p.delta_max (in radians). If it exceeds the limit, say what that
% means for the real boat.
