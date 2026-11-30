%% Isaac: PI / PID position control  (STARTER)
% Oh B-Rudder (MAE 3260). The setup is done; every TODO is yours to do.
% Skills this section shows: controller design to specs, steady-state
% error, integral action, stability range of K_I.
% Checklist: TEAM_GUIDE.md. Numbers: p = params() only.
%
% Chris's chris/chris_position_ss.m covers P and PD on the same plant,
% so your PID with Ki = 0 should reproduce his PD numbers (a good check).

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('Cannot find %s. Download the whole repo and run from its folder.', shared_dir);
end
addpath(shared_dir);
[p, figdir] = setup_section(mfilename('fullpath'));
s = tf('s');

%% 1. Plant: thrust -> position
% TODO: same surge TF as Laya's section, typed here with p.m and p.d.
G = [];

%% 2. Specs
% TODO: choose specs and say why they make sense for this boat.
spec.overshoot_pct = [];
spec.settling_s    = [];

%% 3. PI and PID design
% TODO: choose gains (by hand from the closed-loop characteristic
% polynomial, or by tuning) and show that the specs are met.
Kp = []; Ki = []; Kd = [];

%% 4. Steady-state error under a constant disturbance
% TODO: apply a constant disturbance of p.F_dist newtons. Compare P/PD
% against PI/PID and explain the difference with the final value theorem.

%% 5. Stable range of K_I
% TODO: write the closed-loop characteristic polynomial with all three
% gains, use Routh-Hurwitz to find the K_I limit, then confirm it
% numerically (sweep Ki and check pole() for right-half-plane poles).
Ki_values = [];

%% 6. Check against the simulator
% TODO: run sim/boat_sim (Surge mode) with your gains on the sliders.
% Compare its response with your step() result, and use the thrust limit
% to show integrator windup and why the anti-windup in the sim matters.
