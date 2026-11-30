%% Isaac: setup check for the PI/PID section (steps 1-3)
% Oh B-Rudder (MAE 3260 final group work).
%
% WHAT THIS DOES (run it once after pulling the repo; every line should say PASS)
%   1. Reads every boat number from shared/params.m (nothing is typed here)
%      and compares it with the values proposed in the group email.
%   2. Builds the position plant X/F = 1/(m s^2 + d s) and checks its poles
%      against the state-space matrix A (the same check Chris does).
%   3. Checks that a PID with Ki = 0 reproduces Chris's PD step response, and
%      that the Ki stability limit  Ki < (d + Kd)*Kp/m  agrees with the
%      closed-loop poles (a PASS here means the Routh result is right).
%
% Needs the Control System Toolbox (MATLAB) or the control package (Octave).

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('isaac:missingShared', ['Cannot find the shared folder at\n  %s\n' ...
        'This script needs the whole repo. On GitHub choose Code > Download ZIP, ' ...
        'unzip it, and run from inside its folders.'], shared_dir);
end
addpath(shared_dir);
if exist('OCTAVE_VERSION', 'builtin'), pkg load control; end
p = params();
n_fail = 0;

%% 1. Compare params.m with the values in the group email
% Columns: field in params.m | value from the email | relative tolerance | label.
% The email rounds some numbers (d = 175, max thrust = 3.6 kN), so those get a
% 1% tolerance. The exact params.m value is what every script actually uses.
checks = {
  'm',         2177,        0.001, 'mass [kg]'
  'd',         175,         0.01,  'linear drag [N*s/m]'
  'F_max',     3600,        0.01,  'max thrust [N]'
  'F_dist',    200,         0.001, 'disturbance [N]'
  'K_yaw',     1.5,         0.001, 'Nomoto K [1/s]'
  'T_yaw',     1.5,         0.001, 'Nomoto T [s]'
  'delta_max', 30*pi/180,   0.001, 'rudder limit [rad]'
};
disp('--- 1. params.m vs the group email ---');
for k = 1:size(checks, 1)
  f = checks{k,1};  want = checks{k,2};  tol = checks{k,3};
  if ~isfield(p, f)
    fprintf('FAIL  %-10s is missing from params.m\n', f);
    n_fail = n_fail + 1;
    continue
  end
  got = p.(f);
  ok = abs(got - want) <= tol*abs(want);
  tag = 'PASS';
  if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
  fprintf('%s  %-10s params.m = %-9.5g email = %-9.5g  %s\n', tag, f, got, want, checks{k,4});
end

m = p.m;  d = p.d;
fprintf('\nDerived: velocity time constant m/d = %.2f s, corner d/m = %.4f rad/s\n\n', m/d, d/m);

%% 2. Position plant and its poles
% Laplace of m*x'' + d*x' = F gives X/F = 1/(m s^2 + d s). Its poles must equal
% the eigenvalues of A = [0 1; 0 -d/m]: an integrator (0) and -d/m.
disp('--- 2. position plant ---');
s = tf('s');
G = 1/(m*s^2 + d*s);
A = [0 1; 0 -d/m];
poles_tf = sort(real(pole(G)));
poles_ss = sort(eig(A));
ok = norm(poles_tf - poles_ss) < 1e-9;
tag = 'PASS';
if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
fprintf('%s  poles of 1/(m s^2 + d s) = %s, eig(A) = %s\n', tag, ...
        mat2str(poles_tf', 4), mat2str(poles_ss', 4));

%% 3a. PID with Ki = 0 must match Chris's PD
% Same structure as boat_sim.m: P and I act on the error, D acts on the
% measured position (no derivative kick). Same Kp, Kd and derivative filter
% as chris_position_ss.m, so the two step responses should be identical.
disp(' ');
disp('--- 3a. PID with Ki = 0 vs Chris''s PD ---');
Kp = 500;  zeta = 0.7;
Kd = 2*zeta*sqrt(Kp*m) - d;          % same formula as chris_position_ss.m
Tf = (Kd/Kp)/10;                     % derivative filter, same as Chris
Ki = 0;

Cd  = Kd*s/(Tf*s + 1);               % filtered derivative on the measurement
Cfb = Kp + Ki/s + Cd;                % everything acting on the measured x
T_isaac = minreal((Kp + Ki/s)*feedback(G, Cfb));   % r -> x

C_PD = Kp + Kd*s/(Tf*s + 1);         % Chris's controller
T_PD = minreal(Kp*feedback(G, C_PD));              % Chris's r -> x

t = linspace(0, 120, 6000)';
r = 5;                               % [m] same step as Chris
y_isaac = r*step(T_isaac, t);
y_pd    = r*step(T_PD, t);
err = max(abs(y_isaac - y_pd));
ok = err < 1e-3;
tag = 'PASS';
if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
fprintf('%s  Kp = %g, Kd = %.0f: max |y_PID - y_PD| = %.2e m\n', tag, Kp, Kd, err);
mt = step_metrics(t, y_isaac, r);
fprintf('      overshoot %.1f %%, rise %.1f s, 2%% settling %.1f s\n', ...
        mt.overshoot_pct, mt.rise_time, mt.settling_time);

%% 3b. Ki stability limit  Ki < (d + Kd)*Kp/m
% Routh-Hurwitz on  m s^3 + (d + Kd) s^2 + Kp s + Ki = 0.  At the limit the
% polynomial factors as (s^2 + Kp/m)(m s + d + Kd), so two poles sit on the
% imaginary axis at w = sqrt(Kp/m). Below the limit all poles are in the left
% half plane; above it a pair crosses into the right half plane.
disp(' ');
disp('--- 3b. Ki stability limit ---');
cases = {'PID', Kd; 'PI', 0};
for c = 1:size(cases, 1)
  name = cases{c,1};  Kd_c = cases{c,2};
  Ki_lim = (d + Kd_c)*Kp/m;
  fprintf('%s (Kp = %g, Kd = %.0f): Ki limit = %.1f\n', name, Kp, Kd_c, Ki_lim);
  for scale = [0.5 0.9 1.1 2]
    rts = roots([m, d + Kd_c, Kp, scale*Ki_lim]);
    is_stable = all(real(rts) < 0);
    state = 'unstable';
    if is_stable, state = 'stable'; end
    ok = (is_stable == (scale < 1));
    tag = 'PASS';
    if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
    fprintf('  %s  Ki = %.2f x limit: max Re(pole) = %+.4f -> %s\n', tag, scale, ...
            max(real(rts)), state);
  end
  rts = roots([m, d + Kd_c, Kp, Ki_lim]);
  w_cross = max(abs(imag(rts)));
  ok = abs(w_cross - sqrt(Kp/m)) < 1e-6;
  tag = 'PASS';
  if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
  fprintf('  %s  at the limit the poles sit at +/- j%.4f rad/s (sqrt(Kp/m) = %.4f)\n', ...
          tag, w_cross, sqrt(Kp/m));
end

%% Summary
disp(' ');
if n_fail == 0
  disp('All checks passed. Parameters and the Ki limit are consistent.');
else
  fprintf('%d check(s) FAILED. Do not change numbers in this script: tell the group and fix shared/params.m.\n', n_fail);
end
