%% Isaac: simulate a step and a disturbance with each controller (steps 5-6)
% Oh B-Rudder (MAE 3260 final group work). Position (surge) model:
%
%       m*x'' = -d*x' + F + F_dist
%
% CONTROLLERS COMPARED (same structure as sim/boat_sim.m:
%   F = Kp*(r - x) + Ki*integral(r - x) - Kd*x'   with D on the measurement)
%   1. PI, damped : the best-damped PI, small Kp
%   2. PI, stiff  : a PI with Kp large enough for the disturbance spec
%   3. PID Design A : Kp = 700, Ki = 15, Kd = 1600
%
% WHAT THIS SCRIPT DOES
%   A. Linear simulation (transfer functions): 5 m step and 200 N disturbance.
%      Records overshoot, rise time, 2% and 5% settling, phase margin, peak
%      thrust, disturbance peak and recovery time, and checks the five specs.
%   B. Nonlinear check with the thrust limit (+/- F_max) and integrator
%      windup, with anti-windup on and off, for 5 m and 40 m steps.
%   Figures are saved to ./figures.
%
% All boat numbers come from shared/params.m. Edit the gains below only.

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
figdir = fullfile(here, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

p = params();
m = p.m;  d = p.d;  F_dist = p.F_dist;  F_max = p.F_max;

%% 0. Controllers and specs
names = {'PI damped', 'PI stiff', 'PID (Design A)'};
gains = [   8   0.0065     0      % [Kp  Ki  Kd]
          500   2          0
          700  15       1600];
nC = size(gains, 1);

spec.OS_max   = 10;      % [%]
spec.rise_max = 5;       % [s]  10-90% rise time (added after Design A was chosen)
spec.ts5_max  = 15;      % [s]
spec.PM_min   = 60;      % [deg]
spec.F_max    = F_max;   % [N]
spec.dist_max = 0.3;     % [m]
r = 5;                   % [m] step command for the linear checks

t  = linspace(0, 400, 40001)';   dt = t(2) - t(1);   % long window: the PI cases are slow
tl_fun = @(sig, th) max([0; t(abs(sig) > th)]);      % last time |sig| exceeds th

%% A. Linear simulation
Y = zeros(numel(t), nC);  U = Y;  XD = Y;
R = zeros(nC, 9);        % one row per controller; columns match the table header below
for k = 1:nC
  Kp = gains(k,1);  Ki = gains(k,2);  Kd = gains(k,3);
  den = [m, d + Kd, Kp, Ki];                    % m s^3 + (d+Kd) s^2 + Kp s + Ki
  Tr = tf([Kp Ki], den);                        % r -> x
  Tu = tf(conv([Kp Ki], [m d 0]), den);         % r -> F   (first value = Kp*r)
  Td = tf([1 0], den);                          % F_dist -> x
  L  = tf([Kd Kp Ki], [m d 0 0]);               % loop gain (Kd may be zero)

  y  = r*step(Tr, t);   u = r*step(Tu, t);   xd = F_dist*step(Td, t);
  Y(:,k) = y;  U(:,k) = u;  XD(:,k) = xd;

  mt  = step_metrics(t, y, r);                  % overshoot, rise time, 2% settling
  tl  = tl_fun(y - r, 0.05*r);  ts5 = tl + dt;  if tl >= t(end), ts5 = Inf; end
  tl  = tl_fun(xd, 0.05);       rec5 = tl + dt; if tl >= t(end), rec5 = Inf; end
  tl  = tl_fun(xd, 0.02);       rec2 = tl + dt; if tl >= t(end), rec2 = Inf; end

  w  = logspace(-3, 2, 20000);
  Lw = squeeze(freqresp(L, w));  Lw = Lw(:);
  idx = find(abs(Lw(1:end-1)) > 1 & abs(Lw(2:end)) <= 1, 1, 'last');
  if isempty(idx), PM = NaN; else, PM = mod(angle(Lw(idx))*180/pi + 360, 360) - 180; end

  R(k,:) = [mt.overshoot_pct, mt.rise_time, mt.settling_time, ts5, PM, ...
            max(abs(u)), max(abs(xd)), rec5, rec2];
end

disp('--- A. Step (5 m) and disturbance (F_dist) results, linear model ---');
fprintf('%-15s %7s %7s %8s %8s %6s | %8s | %9s %8s %8s\n', 'controller', ...
        'OS [%]', 'Tr [s]', 'Ts2 [s]', 'Ts5 [s]', 'PM [d]', 'peak F', 'dist pk m', 'rec5 [s]', 'rec2 [s]');
for k = 1:nC
  fprintf('%-15s %7.1f %7.1f %8.1f %8.1f %6.1f | %8.0f | %9.2f %8.1f %8.1f\n', names{k}, ...
          R(k,1), R(k,2), R(k,3), R(k,4), R(k,5), R(k,6), R(k,7), R(k,8), R(k,9));
end
fprintf('(Inf means it did not settle / recover within the %g s window.)\n\n', t(end));

labels = {'overshoot', 'rise time', '5% settling', 'phase margin', 'peak thrust', 'disturbance peak'};
disp('--- Spec check (needs: OS < 10 %, rise < 5 s, Ts5 < 15 s, PM > 60 deg, peak F < F_max, dist peak < 0.3 m) ---');
for k = 1:nC
  ok = [R(k,1) < spec.OS_max, R(k,2) < spec.rise_max, R(k,4) < spec.ts5_max, R(k,5) > spec.PM_min, ...
        R(k,6) < spec.F_max,  R(k,7) < spec.dist_max];
  fprintf('%-15s meets %d of 6.  Fails: %s\n', names{k}, sum(ok), strjoin(labels(~ok), ', '));
end

%% B. Nonlinear check: thrust limit and integrator windup (no disturbance)
% Same simulation as boat_sim.m: RK4, thrust clipped to +/- F_max, and
% anti-windup by clamping (the integral stops growing while saturated).
dtn = 0.05;  tn = (0:dtn:200)';  Nn = numel(tn);
fprintf('\n--- B. Nonlinear (thrust limit %.0f N), no disturbance ---\n', F_max);
fprintf('%-15s %5s %10s %8s %9s %12s\n', 'controller', 'r [m]', 'anti-wind', 'OS [%]', 'peak F', 'saturated [s]');
trace_aw = [];  trace_no = [];
for k = 1:nC
  Kp = gains(k,1);  Ki = gains(k,2);  Kd = gains(k,3);
  for r_cmd = [5 40]
    for aw = [true false]
      x = 0;  v = 0;  z = 0;  Xn = zeros(Nn, 1);  Fn = zeros(Nn, 1);  n_sat = 0;
      for j = 1:Nn
        e = r_cmd - x;
        F_cmd = Kp*e + Ki*z - Kd*v;
        F = min(max(F_cmd, -F_max), F_max);          % actuator limit
        if F ~= F_cmd, n_sat = n_sat + 1; end
        if ~aw || F == F_cmd, z = z + e*dtn; end     % clamping anti-windup
        f = @(s) [s(2); (-d*s(2) + F)/m];            % the boat's ODE
        s = [x; v];
        k1 = f(s);  k2 = f(s + dtn/2*k1);  k3 = f(s + dtn/2*k2);  k4 = f(s + dtn*k3);
        s = s + dtn/6*(k1 + 2*k2 + 2*k3 + k4);
        x = s(1);  v = s(2);
        Xn(j) = x;  Fn(j) = F;
      end
      aw_txt = 'off';  if aw, aw_txt = 'on'; end
      fprintf('%-15s %5g %10s %8.1f %9.0f %12.1f\n', names{k}, r_cmd, aw_txt, ...
              (max(Xn) - r_cmd)/r_cmd*100, max(abs(Fn)), n_sat*dtn);
      if k == nC && r_cmd == 40
        if aw, trace_aw = Xn; else, trace_no = Xn; end
      end
    end
  end
end
disp('A peak thrust equal to F_max means the engine saturated. Compare anti-windup on vs off.');

%% Figures (axis labels with units, legends, titles)
figure('Name', 'Step comparison');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
plot(t, Y, 'LineWidth', 1.5); hold on; xlim([0 150]);
ref_line(r);
% 10% and 90% points for each controller (colored like its curve); Y columns follow 'names'
cols = get(gca, 'ColorOrder');
for k = 1:nC
  j10 = find(Y(:,k) >= 0.1*r, 1);   j90 = find(Y(:,k) >= 0.9*r, 1);
  if ~isempty(j10) && ~isempty(j90) && t(j90) <= 150
    plot(t([j10 j90]), Y([j10 j90], k), 'o', 'Color', cols(mod(k-1, size(cols,1))+1, :), ...
         'MarkerFaceColor', cols(mod(k-1, size(cols,1))+1, :), 'HandleVisibility', 'off');
  end
end
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
title('5 m position command, linear model (dots: 10% and 90% points)');
legend(names, 'Location', 'southeast');
print(fullfile(figdir, 'B1_step_compare.png'), '-dpng', '-r150');

figure('Name', 'Disturbance comparison', 'Position', [100 100 900 380]);
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
subplot(1,2,1);
plot(t, XD, 'LineWidth', 1.5); xlim([0 t(end)]);
xlabel('Time [s]'); ylabel('Position deviation x [m]'); grid on;
title(sprintf('%g N disturbance, all controllers', F_dist));
legend(names, 'Location', 'east');
subplot(1,2,2);
plot(t, XD(:,nC), 'LineWidth', 1.5); hold on; xlim([0 150]);
ref_line(spec.dist_max); ref_line(0.05);
xlabel('Time [s]'); ylabel('Position deviation x [m]'); grid on;
title('PID Design A (dashed: 0.3 m spec, 5 cm band)');
print(fullfile(figdir, 'B2_disturbance_compare.png'), '-dpng', '-r150');

figure('Name', 'Thrust comparison');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
plot(t, U/1e3, 'LineWidth', 1.5); hold on; xlim([0 40]);
ref_line(F_max/1e3);
xlabel('Time [s]'); ylabel('Thrust F [kN]'); grid on;
title(sprintf('Thrust for the 5 m command (dashed = engine limit %.2f kN)', F_max/1e3));
legend(names, 'Location', 'northeast');
print(fullfile(figdir, 'B3_thrust_compare.png'), '-dpng', '-r150');

figure('Name', 'Windup');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
h1 = plot(tn, trace_aw, 'LineWidth', 1.5); hold on;
h2 = plot(tn, trace_no, '--', 'LineWidth', 1.5);
xlim([0 100]); ref_line(40);
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
title('PID Design A, 40 m command, thrust limited: windup');
legend([h1 h2], 'anti-windup on', 'anti-windup off', 'Location', 'southeast');
print(fullfile(figdir, 'B4_windup_PID.png'), '-dpng', '-r150');
fprintf('\nFigures saved to %s\n', figdir);
