%% Isaac: PID design check for the position loop (Design A)
% Oh B-Rudder (MAE 3260 final group work). Position (surge) model:
%
%       m*x'' = -d*x' + F + F_dist
%
% WHAT THIS SCRIPT DOES
%   1. Pole placement: turns target poles (zeta, wn, a) into PID gains.
%   2. Takes the rounded gains of Design A and finds the ACTUAL closed-loop
%      poles, zero, and the Ki stability limit.
%   3. Computes every spec: overshoot, 5% settling, phase margin, peak
%      thrust, disturbance peak error and recovery time. Prints PASS/FAIL.
%   4. Saves five figures to ./figures.
%
% CONTROLLER (same structure as sim/boat_sim.m):
%       F = Kp*(r - x) + Ki*integral(r - x) - Kd*x'
%   P and I act on the error; D acts on the measured velocity, so a step in r
%   causes no derivative kick. All boat numbers come from shared/params.m.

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
m = p.m;  d = p.d;  F_dist = p.F_dist;

%% 0. Specs (edit these, not the code below)
spec.r          = 5;          % [m]   position step command used for the checks
spec.OS_max     = 10;         % [%]   overshoot
spec.ts5_max    = 15;         % [s]   5% settling time
spec.PM_min     = 60;         % [deg] phase margin of the loop gain
spec.F_max      = p.F_max;    % [N]   peak thrust must stay below the engine limit
spec.dist_max   = 0.3;        % [m]   peak position error after the F_dist step
spec.rise_max    = 5;         % [s]   10-90% rise time (added after Design A was chosen, see report)
spec.t_recover  = NaN;        % [s]   YOUR CALL: allowed time to get back within
                              %       5 cm after the disturbance. NaN = report only.
r = spec.r;

%% 1. Pole placement: from target poles to gains
% The closed loop with this PID is third order:
%     m s^3 + (d + Kd) s^2 + Kp s + Ki = 0
% Choose the poles as a damped pair plus one slow real pole:
%     m (s + a)(s^2 + 2 zeta wn s + wn^2)
% Matching coefficients of the two polynomials gives the gains directly:
%     Kd = m (a + 2 zeta wn) - d
%     Kp = m (wn^2 + 2 zeta wn a)
%     Ki = m a wn^2
% Design intent: zeta ~ 0.7 for low overshoot, wn sets speed (limited by the
% thrust: the first thrust command is Kp*r), and a small 'a' keeps Ki small.
zeta_t = 0.72;   wn_t = 0.55;   a_t = 0.0227;      % target poles
Kd_t = m*(a_t + 2*zeta_t*wn_t) - d;
Kp_t = m*(wn_t^2 + 2*zeta_t*wn_t*a_t);
Ki_t = m*a_t*wn_t^2;
fprintf('--- 1. Pole placement ---\n');
fprintf('Target poles: zeta = %.2f, wn = %.2f rad/s, a = %.4f 1/s\n', zeta_t, wn_t, a_t);
fprintf('Gains from the formulas: Kp = %.1f, Ki = %.2f, Kd = %.1f\n', Kp_t, Ki_t, Kd_t);

% Round to practical values. This is Design A.
Kp = 700;   Ki = 15;   Kd = 1600;
fprintf('Rounded (Design A):      Kp = %g, Ki = %g, Kd = %g\n\n', Kp, Ki, Kd);

%% 2. Actual closed-loop poles, zero and Ki limit
den = [m, d + Kd, Kp, Ki];
cl_poles = roots(den);
[~, order] = sort(abs(imag(cl_poles)), 'descend');
cl_poles = cl_poles(order);          % complex pair first, real pole last
fprintf('--- 2. Closed-loop poles of Design A ---\n');
for k = 1:numel(cl_poles)
  fprintf('pole %d: %+.4f %+.4fj\n', k, real(cl_poles(k)), imag(cl_poles(k)));
end
has_pair = abs(imag(cl_poles(1))) > 1e-9;
wn = NaN;  zeta = NaN;  a = NaN;     % filled in below when the poles are a pair + real pole
if has_pair
  wn   = abs(cl_poles(1));
  zeta = -real(cl_poles(1))/wn;
  a    = -real(cl_poles(3));
  fprintf('Dominant pair: wn = %.4f rad/s, zeta = %.3f\n', wn, zeta);
  fprintf('Slow real pole: a = %.4f 1/s (time constant 1/a = %.0f s)\n', a, 1/a);
  % Round trip: the formulas must give back the gains we typed in.
  fprintf('Round trip through the formulas: Kp = %.2f, Ki = %.2f, Kd = %.2f\n', ...
          m*(wn^2 + 2*zeta*wn*a), m*a*wn^2, m*(a + 2*zeta*wn) - d);
  % Second-order rules of thumb for the pair alone (for comparison)
  OS_est = 100*exp(-pi*zeta/sqrt(1 - zeta^2));
  ts5_est = 3/(zeta*wn);
  fprintf('Second-order estimate for the pair: overshoot %.1f %%, 5%% settling %.1f s\n', OS_est, ts5_est);
else
  warning('isaac:noPair', 'All three poles are real, so zeta and wn are not defined for these gains.');
end
fprintf('Zero of the command response (r -> x): s = %.4f 1/s\n', -Ki/Kp);
Ki_lim = (d + Kd)*Kp/m;
fprintf('Ki stability limit (Routh) = %.0f; Ki = %g is %.1f %% of the limit\n\n', Ki_lim, Ki, 100*Ki/Ki_lim);

%% 3. Transfer functions
% Command to position: with D on the measurement the numerator is Kp s + Ki.
Tr = tf([Kp Ki], den);                    % r -> x
% Command to thrust: F = (Kp + Ki/s)(r - x) - Kd s x simplifies to
%     F/r = (Kp s + Ki)(m s^2 + d s) / den        (first thrust value = Kp*r)
Tu = tf(conv([Kp Ki], [m d 0]), den);     % r -> F
% Disturbance force to position (the position error is minus this).
Td = tf([1 0], den);                      % F_dist -> x
% Loop gain, C(s) = Kp + Ki/s + Kd s, plant G = 1/(m s^2 + d s)
L  = tf([Kd Kp Ki], [m d 0 0]);

%% 4. Compute the specs
t  = linspace(0, 150, 15001)';   dt = t(2) - t(1);

% 4a. Command following (5 m step)
y  = r*step(Tr, t);
mt = step_metrics(t, y, r);              % overshoot, rise time, 2% settling (shared helper)
% Rise time: first time the response reaches 10% and 90% of the final value r
i10 = find(y >= 0.1*r, 1);   i90 = find(y >= 0.9*r, 1);
t10 = t(i10);   t90 = t(i90);   t_rise = t90 - t10;
tl  = max([0; t(abs(y - r) > 0.05*r)]);  % last time outside the +/-5% band
ts5 = tl + dt;
if tl >= t(end), ts5 = Inf; end

% 4b. Thrust for the same step
u = r*step(Tu, t);
F_peak = max(abs(u));
r_max  = p.F_max/Kp;                     % biggest step that does not saturate

% 4c. Disturbance (constant F_dist switched on at t = 0, command r = 0)
xd = F_dist*step(Td, t);
d_peak = max(abs(xd));
[~, i_pk] = max(abs(xd));
tl5 = max([0; t(abs(xd) > 0.05)]);   rec5 = tl5 + dt;  if tl5 >= t(end), rec5 = Inf; end
tl2 = max([0; t(abs(xd) > 0.02)]);   rec2 = tl2 + dt;  if tl2 >= t(end), rec2 = Inf; end

% 4d. Phase margin from the loop gain: PM = 180 deg + phase at the gain crossover
w  = logspace(-3, 2, 20000);
Lw = squeeze(freqresp(L, w));   Lw = Lw(:);
idx = find(abs(Lw(1:end-1)) > 1 & abs(Lw(2:end)) <= 1, 1, 'last');
if isempty(idx)
  PM = NaN;  wc = NaN;
else
  wc = w(idx);
  PM = mod(angle(Lw(idx))*180/pi + 360, 360) - 180;
end

%% 5. Spec table
% Columns: label | value | limit | rule
checks = {
  'Overshoot [%]',            mt.overshoot_pct, spec.OS_max,   '<'
  'Rise time 10-90% [s]',     t_rise,           spec.rise_max, '<'
  '5% settling time [s]',     ts5,              spec.ts5_max,  '<'
  'Phase margin [deg]',       PM,               spec.PM_min,   '>'
  'Peak thrust [N]',          F_peak,           spec.F_max,    '<'
  'Disturbance peak [m]',     d_peak,           spec.dist_max, '<'
};
fprintf('--- 3. Spec check: Kp = %g, Ki = %g, Kd = %g ---\n', Kp, Ki, Kd);
n_fail = 0;
for k = 1:size(checks, 1)
  val = checks{k,2};  lim = checks{k,3};
  if strcmp(checks{k,4}, '<'), ok = val < lim; else ok = val > lim; end
  tag = 'PASS';
  if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
  fprintf('%s  %-24s %10.3f   (need %s %g)\n', tag, checks{k,1}, val, checks{k,4}, lim);
end
fprintf('\nReported (not graded unless you set spec.t_recover):\n');
fprintf('  Disturbance %g N: peak %.3f m at t = %.1f s\n', F_dist, d_peak, t(i_pk));
fprintf('  Back within 5 cm after %.0f s, within 2 cm after %.0f s\n', rec5, rec2);
fprintf('  2%% settling of the 5 m step: %.1f s (the slow pole at -%.4f leaves a tail)\n', mt.settling_time, a);
fprintf('  Gain crossover %.3f rad/s (rise time is graded in the spec table above)\n', wc);
fprintf('  Peak thrust is the first value, Kp*r = %.0f N. Largest unsaturated step: %.2f m\n', Kp*r, r_max);
if ~isnan(spec.t_recover)
  if rec5 <= spec.t_recover, tag = 'PASS'; else, tag = 'FAIL'; n_fail = n_fail + 1; end
  fprintf('%s  Recovery within 5 cm: %.0f s (need <= %g s)\n', tag, rec5, spec.t_recover);
end
if n_fail == 0
  disp('All graded specs met.');
else
  fprintf('%d graded spec(s) not met.\n', n_fail);
end

%% 6. Figures (axis labels with units, legends, titles)
figure('Name', 'Command step');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
h1 = plot(t, y, 'LineWidth', 1.5); hold on; xlim([0 40]);
ref_line(r); ref_line(1.05*r); ref_line(0.95*r);
% Rise-time markers (t10, t90 computed in section 4a)
h2 = plot([t10 t90], [0.1*r 0.9*r], 'ko', 'MarkerFaceColor', 'k');
xline(t10, ':k'); xline(t90, ':k');
text(t90 + 0.5, 0.5*r, sprintf('t_{10} = %.2f s\nt_{90} = %.2f s\nrise time = %.2f s', t10, t90, t90 - t10), ...
     'Color', 'k', 'VerticalAlignment', 'middle');
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
title(sprintf('5 m command: overshoot %.1f %%, rise %.1f s, 5%% settling %.1f s', mt.overshoot_pct, t90 - t10, ts5));
legend([h1 h2], sprintf('PID: Kp = %g, Ki = %g, Kd = %g', Kp, Ki, Kd), '10% and 90% points', 'Location', 'southeast');
print(fullfile(figdir, 'A1_step_response.png'), '-dpng', '-r150');

figure('Name', 'Thrust');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
h2 = plot(t, u/1e3, 'LineWidth', 1.5); hold on; xlim([0 40]);
ref_line(p.F_max/1e3);
xlabel('Time [s]'); ylabel('Thrust F [kN]'); grid on;
title(sprintf('Thrust for the 5 m command (peak %.2f kN, dashed = engine limit %.2f kN)', F_peak/1e3, p.F_max/1e3));
legend(h2, 'Thrust command', 'Location', 'northeast');
print(fullfile(figdir, 'A2_thrust.png'), '-dpng', '-r150');

figure('Name', 'Disturbance');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
h3 = plot(t, xd, 'LineWidth', 1.5); hold on; xlim([0 t(end)]);
ref_line(spec.dist_max); ref_line(0.05);
xlabel('Time [s]'); ylabel('Position deviation x [m]'); grid on;
title(sprintf('%g N disturbance: peak %.2f m, within 5 cm after %.0f s', F_dist, d_peak, rec5));
legend(h3, 'Position deviation', 'Location', 'northeast');
print(fullfile(figdir, 'A3_disturbance.png'), '-dpng', '-r150');

figure('Name', 'Loop gain');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
margin(L); grid on;
print(fullfile(figdir, 'A4_loopgain_margins.png'), '-dpng', '-r150');

figure('Name', 'Poles');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
h5 = plot(real(cl_poles), imag(cl_poles), 'x', 'MarkerSize', 10, 'LineWidth', 2); hold on;
h6 = plot(-Ki/Kp, 0, 'o', 'MarkerSize', 8, 'LineWidth', 1.5);
plot([0 0], ylim, 'k:');
xlabel('Real part [1/s]'); ylabel('Imaginary part [rad/s]'); grid on;
title('Closed-loop poles (x) and command-response zero (o)');
legend([h5 h6], 'Closed-loop poles', 'Zero of r \rightarrow x', 'Location', 'northwest');
print(fullfile(figdir, 'A5_poles.png'), '-dpng', '-r150');
fprintf('\nFigures saved to %s\n', figdir);
