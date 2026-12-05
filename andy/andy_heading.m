%% Heading block diagrams, disturbance and sensor-filter analysis
% Oh B-Rudder (MAE 3260 final group work). First-order Nomoto yaw model of the
% Black Sea's GARC USV:
%
% T*w_dot + w = K*u,   w = y_dot (yaw rate)      ->     G(s) = Y/U = K / (s (T s + 1))
%
% MAE 3260 Lecture 10 Notation Mapping (Slide 7):
%   r       : reference input (commanded heading) [deg]
%   y       : measurement output (actual heading) [deg]
%   u       : control input (rudder command delta) [deg]
%   d       : disturbance input (wind/current offset) [deg]
%   n       : sensor noise input (compass/GPS noise) [deg]
%   e       : control error (r - y_meas) [deg]
%   K(s)    : primary controller / forward path
%   K2(s)   : internal feedback controller (measurement path)

clear; close all; clc; 
here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('USVsim:missingShared', ['Cannot find the shared folder at\n  %s\n' ...
        'This script needs the whole repo, not just this file.'], shared_dir);
end
addpath(shared_dir); addpath(here);
if exist('OCTAVE_VERSION', 'builtin'), pkg load control; end
figdir = fullfile(here, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

p = params();
K = p.K_yaw;  T = p.T_yaw;
dmax = rad2deg(p.delta_max); % rudder limit [deg]
fprintf('Nomoto: K = %.2f 1/s, T = %.2f s, rudder limit = %.0f deg\n\n', K, T, dmax);

%% 0. Analysis choices
r_val     = 20;      % reference step command r [deg]
d_val     = 3;       % disturbance input d, equivalent constant rudder offset [deg]
sigma_n   = 1.0;     % sensor noise 1-sigma [deg]
Ts_n      = 0.1;     % sensor sample time [s] (10 Hz)
tau_f     = 0.2;     % default sensor filter time constant [s]
tau_list  = [0 0.05 0.2 0.5];   % sweep for step-response comparison (0 = unfiltered)
zeta_t    = 0.7;     % target damping ratio of closed loop
wn_t      = 0.8;     % target natural frequency [rad/s]
N_d       = 5;       % derivative filter pole multiplier
Ti        = 8;       % PID integral time [s]

%% 1. Block diagrams
draw_heading_diagrams(figdir);

%% 2. Plant and controller transfer functions
s = tf('s');
G  = tf(K, [T 1 0]);           % plant G(s): control input u -> output y
Gr = tf(K, [T 1]);             % control input u -> yaw rate
disp('G(s) = Y/U:'); G
fprintf('Poles of G: %s  (integrator + real pole at -1/T = %.3f)\n\n', mat2str(pole(G)', 4), -1/T);

% PD design by pole placement on the ideal loop (F = 1):
Kp = T*wn_t^2/K;
Kd = (2*zeta_t*wn_t*T - 1)/K;
if Kd < 0
  error('Kd < 0: the plant is already more damped than the target. Lower zeta_t or wn_t.');
end
Tn = (Kd/Kp)/N_d; 
Ki = Kp/Ti;
Ki_max = (1 + K*Kd)*Kp/T; 
fprintf('PD : Kp = %.3f, Kd = %.3f s, Tn = %.3f s   (zeta = %.2f, wn = %.2f rad/s)\n', Kp, Kd, Tn, zeta_t, wn_t);
fprintf('PID: Ki = %.3f  (Routh limit on Ki: %.3f)\n\n', Ki, Ki_max);
if Ki >= Ki_max, error('Ki is above the Routh stability limit; increase Ti.'); end

% Two-degree-of-freedom structure using K(s) and K2(s): u = K(s)*r - K2(s)*y_meas
%   K(s)  : primary controller acting on reference
%   K2(s) : internal feedback controller acting on measurement
K_PD      = tf(Kp, 1);
K2_PD     = Kp + Kd*s/(Tn*s + 1);
K_PID     = Kp + Ki/s;
K2_PID    = Kp + Ki/s + Kd*s/(Tn*s + 1);

%% 3. Block-diagram algebra (Laplace-domain transfer functions)
% Signals: r (reference), d (disturbance), n (sensor noise)
%   y       = G (u + d)
%   u       = K(s) * r - K2(s) * y_meas
%   y_meas  = F (y + n)
% Let loop gain L = K2(s) * F * G. Then:
%   Y/R = K(s) * G / (1 + L)      (reference tracking)
%   Y/D = G / (1 + L)             (disturbance rejection)

F0 = sensor_filter(0);   Ff = sensor_filter(tau_f);

L_f      = K2_PD * Ff * G;
Tr_alg   = minreal(K_PD * G / (1 + L_f));
Tr_fb    = K_PD * feedback(G, K2_PD * Ff);
Td_alg   = minreal(G / (1 + L_f));
Td_fb    = feedback(G, K2_PD * Ff);

% Check: hand algebra (Tr_alg, Td_alg) must equal MATLAB's feedback() result
% at every frequency.
w_chk = logspace(-3, 3, 400);
fr = @(sys) squeeze(freqresp(sys, w_chk));
err_r = max(abs(fr(Tr_alg) - fr(Tr_fb)));
err_d = max(abs(fr(Td_alg) - fr(Td_fb)));
fprintf('Algebra vs feedback(): max |Y/R difference| = %.1e, max |Y/D difference| = %.1e\n', err_r, err_d);
if max(err_r, err_d) > 1e-6
  error('Block-diagram algebra does not match feedback(); recheck the derivation.');
end

fprintf('Laplace-domain check (PD + filter tau_f = %.2f s):\n', tau_f);
fprintf('Closed-loop poles (PD + filter): %s\n', mat2str(pole(Tr_fb)', 4));
fprintf('Disturbance DC gain of Y/D = %.3f (= 1/Kp = %.3f) -> offset %.2f deg for d = %g deg\n\n', ...
        dcgain(Td_fb), 1/Kp, d_val/Kp, d_val);

disp('Reference-to-output Y/R (PD + filter):'); Tr_fb
disp('Disturbance-to-output Y/D (PD + filter):');     Td_fb

%% 4. Open loop vs closed loop (step responses)
t = linspace(0, 40, 4001)';
u_ol = 5;                                   % open-loop control input step [deg]
y_ol = u_ol * step(G,  t);
rate_ol = u_ol * step(Gr, t);

T_cl0 = K_PD * feedback(G, K2_PD * F0);
U_cl0 = K_PD * feedback(1, G * K2_PD * F0);
y_cl  = r_val * step(T_cl0, t);
u_cl  = r_val * step(U_cl0, t);
m_cl  = step_metrics(t, y_cl, r_val);

figure('Name', 'Open vs closed loop', 'Position', [100 100 950 650]);
subplot(2,2,1); plot(t, y_ol, 'LineWidth', 1.5); grid on;
xlabel('Time [s]'); ylabel('Heading \theta [deg]');
title(sprintf('Open loop: %g deg rudder step, heading ramps', u_ol));
subplot(2,2,2); plot(t, y_cl, 'LineWidth', 1.5); hold on; ref_line(r_val); grid on;
xlabel('Time [s]'); ylabel('Heading \theta [deg]');
title(sprintf('Closed loop PD: %g deg reference step (OS %.1f%%, Ts %.1f s)', r_val, m_cl.overshoot_pct, m_cl.settling_time));
subplot(2,2,3); plot(t, rate_ol, 'LineWidth', 1.5); hold on; ref_line(K*u_ol); grid on;
xlabel('Time [s]'); ylabel('Yaw rate [deg/s]');
title(sprintf('Open loop yaw rate: settles at K\\psi =%.1f deg/s', K*u_ol));
subplot(2,2,4); plot(t, u_cl, 'LineWidth', 1.5); hold on;
ref_line(dmax); ref_line(-dmax); grid on;
xlabel('Time [s]'); ylabel('Rudder \psi [deg]');
title(sprintf('Closed loop rudder command (peak %.1f deg, limit \\pm%.0f deg)', max(abs(u_cl)), dmax));
print(fullfile(figdir, '06_open_vs_closed.png'), '-dpng', '-r150');

%% 5. Disturbance rejection: constant wind/current torque
t_d = linspace(0, 80, 8001)';
y_dist_ol  = d_val * step(G, t_d);
y_dist_PD  = d_val * step(feedback(G, K2_PD * F0), t_d);
y_dist_PID = d_val * step(feedback(G, K2_PID * F0), t_d);
fprintf('PID closed-loop poles (F = 1): %s\n', mat2str(pole(feedback(G, K2_PID * F0))', 4));
fprintf('Disturbance offset: PD = %.2f deg (theory %.2f), PID -> %.3f deg at t = %g s\n\n', ...
        y_dist_PD(end), d_val/Kp, y_dist_PID(end), t_d(end));

figure('Name', 'Disturbance rejection', 'Position', [100 100 950 380]);
subplot(1,2,1); plot(t_d, y_dist_ol, 'LineWidth', 1.5); grid on;
xlabel('Time [s]'); ylabel('Heading error \theta [deg]');
title(sprintf('Open loop: %g deg disturbance, unbounded drift', d_val));
subplot(1,2,2); plot(t_d, y_dist_PD, t_d, y_dist_PID, 'LineWidth', 1.5); hold on;
ref_line(d_val/Kp); grid on;
legend('PD', 'PID', 'd/K_p', 'Location', 'northeast');
xlabel('Time [s]'); ylabel('Heading error \theta [deg]');
title(sprintf('Closed loop: PD offset d/K_p = %.1f deg, PID removes it', d_val/Kp));
print(fullfile(figdir, '07_disturbance_open_vs_closed.png'), '-dpng', '-r150');

%% 5b. PD vs PI vs PID on heading (same Kp, Ki, Kd; ideal sensor F = 1)
% PI is the PID without its D-term, acting on the error: u = (Kp + Ki/s)(r - y).
% Routh on T s^3 + s^2 + K*Kp s + K*Ki: stable only for Ki < Kp/T.
K_PI = Kp + Ki/s;
fprintf('PI : Kp = %.3f, Ki = %.3f  (Routh limit on Ki without D: %.3f)\n', Kp, Ki, Kp/T);
if Ki >= Kp/T, error('PI is unstable with these gains: need Ki < Kp/T.'); end
ctrl = {'PD', K_PD, K2_PD;  'PI', K_PI, K_PI;  'PID', K_PID, K2_PID};   % name | K(s) | K2(s)
nc = size(ctrl, 1);
t_c = linspace(0, 80, 8001)';
y_ref = zeros(numel(t_c), nc);  y_dst = y_ref;  lab_r = cell(1, nc);  lab_d = lab_r;
fprintf('%-5s %8s %8s %8s %12s %14s\n', 'ctrl', 'OS[%]', 'Ts[s]', 'PM[deg]', 'dist pk[deg]', 'offset[deg]');
for i = 1:nc
  Kf = ctrl{i,2};  Kb = ctrl{i,3};
  y_ref(:, i) = r_val * step(minreal(Kf * feedback(G, Kb)), t_c);     % theta/r
  y_dst(:, i) = d_val * step(minreal(feedback(G, Kb)), t_c);          % theta/d
  mi = step_metrics(t_c, y_ref(:, i), r_val);
  [~, PMi] = margin(Kb * G);
  fprintf('%-5s %8.1f %8.1f %8.1f %12.2f %14.3f\n', ctrl{i,1}, mi.overshoot_pct, mi.settling_time, ...
          PMi, max(abs(y_dst(:, i))), y_dst(end, i));
  lab_r{i} = sprintf('%s (OS %.1f%%, Ts %.1f s)', ctrl{i,1}, mi.overshoot_pct, mi.settling_time);
  lab_d{i} = sprintf('%s (offset %.2f deg)', ctrl{i,1}, y_dst(end, i));
end
fprintf('\n');

figure('Name', 'PD vs PI vs PID', 'Position', [100 100 950 400]);
subplot(1,2,1); plot(t_c, y_ref, 'LineWidth', 1.5); hold on; ref_line(r_val); grid on;
legend(lab_r{:}, 'Location', 'southeast'); xlim([0 40]);
xlabel('Time [s]'); ylabel('Heading \theta [deg]');
title(sprintf('%g deg heading step', r_val));
subplot(1,2,2); plot(t_c, y_dst, 'LineWidth', 1.5); hold on; ref_line(d_val/Kp); grid on;
legend(lab_d{:}, 'Location', 'northeast');
xlabel('Time [s]'); ylabel('Heading error \theta [deg]');
title(sprintf('%g deg disturbance (dashed: d/K_p)', d_val));
print(fullfile(figdir, '10_pd_pi_pid_compare.png'), '-dpng', '-r150');

%% 6. Sensor filter effect on response speed (step response)
nt = numel(tau_list);
cols = lines(nt);
lab  = cell(1, nt);
res  = struct('OS', zeros(1,nt), 'Tr', zeros(1,nt), 'Ts', zeros(1,nt), 'pk', zeros(1,nt), 'PM', zeros(1,nt));
y_all = zeros(numel(t), nt);  u_all = y_all;

for i = 1:nt
  Fi = sensor_filter(tau_list(i));
  Ti_ = K_PD * feedback(G, K2_PD * Fi);                 % Y/R
  Ui_ = K_PD * feedback(1, G * K2_PD * Fi);               % U/R
  y_all(:, i) = r_val * step(Ti_, t);
  u_all(:, i) = r_val * step(Ui_, t);
  mi = step_metrics(t, y_all(:, i), r_val);
  res.OS(i) = mi.overshoot_pct;  
  res.Tr(i) = mi.rise_time;
  res.Ts(i) = mi.settling_time;  
  res.pk(i) = max(abs(u_all(:, i)));
  [~, res.PM(i)] = margin(K2_PD * Fi * G);                % phase margin of the loop L = K2*F*G [deg]
  if tau_list(i) == 0, lab{i} = 'unfiltered'; else, lab{i} = sprintf('\\tau_f = %g s', tau_list(i)); end
end

figure('Name', 'Sensor filter: step response speed', 'Position', [100 100 950 420]);
subplot(1,2,1); hold on;
for i = 1:nt, plot(t, y_all(:, i), 'Color', cols(i,:), 'LineWidth', 1.5); end
ref_line(r_val); grid on; legend(lab{:}, 'Location', 'southeast');
xlabel('Time [s]'); ylabel('Heading \theta [deg]'); title('Step response (filtered vs unfiltered)');
subplot(1,2,2); hold on;
for i = 1:nt, plot(t, u_all(:, i), 'Color', cols(i,:), 'LineWidth', 1.5); end
ref_line(dmax); ref_line(-dmax); grid on;
xlabel('Time [s]'); ylabel('Rudder \psi [deg]'); title(sprintf('Rudder demand (limit \\pm%.0f deg)', dmax));
print(fullfile(figdir, '08_filter_step_response.png'), '-dpng', '-r150');

fprintf('PD + sensor filter response speed (%g deg step):\n', r_val);
fprintf('%-16s %8s %8s %8s %8s %12s\n', 'filter', 'PM[deg]', 'OS[%]', 'Tr[s]', 'Ts[s]', 'peak u[deg]');
for i = 1:nt
  fprintf('%-16s %8.1f %8.1f %8.2f %8.1f %12.1f\n', strrep(lab{i}, '\tau_f', 'tau_f'), ...
          res.PM(i), res.OS(i), res.Tr(i), res.Ts(i), res.pk(i));
end
fprintf(['Trade-off: a slower filter (larger tau_f) adds lag, so phase margin drops and overshoot rises.\n' ...
         'Peak u is Kp*r = %.1f deg in every case: the PD acts on the measurement, so the step reaches u\n' ...
         'only through Kp, and the filter cannot change that first value.\n\n'], Kp*r_val);
if any(res.pk > dmax)
  fprintf('WARNING: peak control input exceeds %.0f deg for at least one case.\n\n', dmax);
else
  fprintf('Control limit check OK: all peaks below the %.0f deg limit.\n\n', dmax);
end

%% 7. Noise rejection: sensor noise in time domain (holding constant reference)
if exist('OCTAVE_VERSION', 'builtin'), randn('state', 1); else, rng(1); end
dt = 0.02;  Tsim = 40;
tn = (0:dt:Tsim)';
ns = sigma_n * randn(ceil(Tsim/Ts_n) + 2, 1);
n_t = ns(floor(tn/Ts_n) + 1);                       % sample-and-hold noise n [deg]
tau_cmp = [0 tau_f 0.5];
colsn = lines(numel(tau_cmp));
u_noise = zeros(numel(tn), numel(tau_cmp));  y_noise = u_noise;  labn = cell(1, numel(tau_cmp));

for i = 1:numel(tau_cmp)
  Fi = sensor_filter(tau_cmp(i));
  Gnd = -feedback(K2_PD * Fi, G);                   % noise n -> control u
  Gnp = -feedback(K2_PD * Fi * G, 1);               % noise n -> output y
  u_noise(:, i) = lsim(Gnd, n_t, tn);
  y_noise(:, i) = lsim(Gnp, n_t, tn);
  if tau_cmp(i) == 0, labn{i} = 'unfiltered'; else, labn{i} = sprintf('\\tau_f = %g s', tau_cmp(i)); end
end

figure('Name', 'Noise rejection (time)', 'Position', [100 100 950 650]);
subplot(3,1,1); plot(tn, n_t, 'Color', [0.5 0.5 0.5]); grid on;
ylabel('Sensor noise n [deg]'); title(sprintf('Sensor noise input (\\sigma = %g deg, %g Hz)', sigma_n, 1/Ts_n));
subplot(3,1,2); hold on;
for i = 1:numel(tau_cmp), plot(tn, u_noise(:, i), 'Color', colsn(i,:), 'LineWidth', 1); end
grid on; legend(labn{:}, 'Location', 'northeast'); ylabel('Rudder \psi [deg]');
title('Rudder chatter caused by sensor noise');
subplot(3,1,3); hold on;
for i = 1:numel(tau_cmp), plot(tn, y_noise(:, i), 'Color', colsn(i,:), 'LineWidth', 1.2); end
grid on; xlabel('Time [s]'); ylabel('Heading error \theta [deg]');
title('Heading wander caused by sensor noise');
print(fullfile(figdir, '09_noise_time_domain.png'), '-dpng', '-r150');

fprintf('\nDone. Figures saved to %s\n', figdir);