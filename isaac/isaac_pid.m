%% Isaac: PI / PID position control
% Oh B-Rudder (MAE 3260 final group work). Position (surge) model:
%
%       m*x'' = -d*x' + F + F_dist        X/F = 1 / (m s^2 + d s)
%
% CONTROLLER (same structure as sim/boat_sim.m):
%       F = Kp*(r - x) + Ki*integral(r - x) - Kd*x'
%   P and I act on the error; D acts on the measured velocity, so a step in r
%   causes no derivative kick. All boat numbers come from shared/params.m.
%
% WHAT THIS SCRIPT DOES
%   1. Pole placement: turns target poles (zeta, wn, a) into PID gains, then
%      rounds them to Design A.
%   2. Design A in detail: actual closed-loop poles, zero, Ki stability limit.
%   3. Linear analysis of three controllers (PI damped, PI stiff, PID Design A):
%      5 m step, F_dist disturbance, phase margin, peak thrust. Detailed
%      PASS/FAIL for Design A, then a side-by-side table and spec count.
%   4. Nonlinear check with the thrust limit (+/- F_max) and integrator
%      windup, anti-windup on and off, for 5 m and 40 m steps.
%   5. Figures A1-A5 (Design A) and B1-B4 (comparison), saved to ./figures.
%
% Edit the specs and gains in section 0 only.
% (Consolidated from isaac_pid_design.m and isaac_compare.m.)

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

%% 0. Specs and controllers (edit these, not the code below)
spec.r          = 5;          % [m]   position step command used for the checks
spec.OS_max     = 10;         % [%]   overshoot
spec.rise_max   = 5;          % [s]   10-90% rise time (added after Design A was chosen, see report)
spec.ts5_max    = 15;         % [s]   5% settling time
spec.PM_min     = 60;         % [deg] phase margin of the loop gain
spec.F_max      = F_max;      % [N]   peak thrust must stay below the engine limit
spec.dist_max   = 0.3;        % [m]   peak position error after the F_dist step
spec.t_recover  = NaN;        % [s]   YOUR CALL: allowed time to get back within
                              %       5 cm after the disturbance. NaN = report only.
r = spec.r;

% P and PD use Chris's gains (chris_position_ss.m): Kp = 500, Kd for zeta = 0.7.
% They have no integral action, so they should leave a steady offset of
% F_dist/Kp under the disturbance; the PI and PID rows should remove it.
Kp_c = 500;   Kd_c = 2*0.7*sqrt(Kp_c*m) - d;
names = {'P', 'PD', 'PI damped', 'PI stiff', 'PID (Design A)'};
% [Kp  Ki  Kd], one row per controller:
gains = [Kp_c   0        0        % P (Chris)
         Kp_c   0        Kd_c     % PD (Chris)
            8   0.0065   0        % PI damped: the best-damped PI, small Kp
          500   2        0        % PI stiff: Kp large enough for the disturbance spec
          700  15     1600];      % PID Design A: rounded from the pole placement in section 1
iA = find(strcmp(names, 'PID (Design A)'));   % row of Design A
nC = size(gains, 1);

% One time grid for every linear simulation: long, because the PI cases are slow.
t  = linspace(0, 400, 40001)';   dt = t(2) - t(1);
tl_fun = @(sig, th) max([0; t(abs(sig) > th)]);      % last time |sig| exceeds th
w  = logspace(-3, 2, 20000);                          % frequency grid for the phase margin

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
Kp = gains(iA,1);  Ki = gains(iA,2);  Kd = gains(iA,3);   % rounded to practical values
fprintf('Rounded (Design A):      Kp = %g, Ki = %g, Kd = %g\n\n', Kp, Ki, Kd);

%% 2. Design A: actual closed-loop poles, zero and Ki limit
den = [m, d + Kd, Kp, Ki];
cl_poles = roots(den);
[~, order] = sort(abs(imag(cl_poles)), 'descend');
cl_poles = cl_poles(order);          % complex pair first, real pole last
fprintf('--- 2. Closed-loop poles of Design A ---\n');
for k = 1:numel(cl_poles)
  fprintf('pole %d: %+.4f %+.4fj\n', k, real(cl_poles(k)), imag(cl_poles(k)));
end
has_pair = abs(imag(cl_poles(1))) > 1e-9;
a = NaN;                             % slow real pole, filled in when the poles are a pair + real pole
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
  fprintf('Second-order estimate for the pair: overshoot %.1f %%, 5%% settling %.1f s\n', ...
          100*exp(-pi*zeta/sqrt(1 - zeta^2)), 3/(zeta*wn));
else
  warning('isaac:noPair', 'All three poles are real, so zeta and wn are not defined for these gains.');
end
fprintf('Zero of the command response (r -> x): s = %.4f 1/s\n', -Ki/Kp);
Ki_lim = (d + Kd)*Kp/m;
fprintf('Ki stability limit (Routh) = %.0f; Ki = %g is %.1f %% of the limit\n\n', Ki_lim, Ki, 100*Ki/Ki_lim);

%% 3. Linear analysis of every controller
% Transfer functions (D on the measurement):
%   r -> x      : (Kp s + Ki) / den
%   r -> F      : (Kp s + Ki)(m s^2 + d s) / den      (first thrust value = Kp*r)
%   F_dist -> x : s / den                              (position error is minus this)
%   loop gain   : C(s) G(s) = (Kd s^2 + Kp s + Ki) / (m s^3 + d s^2)
Y = zeros(numel(t), nC);  U = Y;  XD = Y;
R = zeros(nC, 12);   % one row per controller; column indices named after the loop (iOS, iTr, ...)
L_all = cell(1, nC);
for k = 1:nC
  Kp = gains(k,1);  Ki = gains(k,2);  Kd = gains(k,3);
  den = [m, d + Kd, Kp, Ki];
  Tr = tf([Kp Ki], den);
  Tu = tf(conv([Kp Ki], [m d 0]), den);
  Td = tf([1 0], den);
  L  = tf([Kd Kp Ki], [m d 0 0]);
  if Ki == 0   % P / PD: the factor s cancels exactly; remove it so step() has no spurious pole at 0
    Tr = minreal(Tr);  Tu = minreal(Tu);  Td = minreal(Td);  L = minreal(L);
  end
  L_all{k} = L;

  y  = r*step(Tr, t);   u = r*step(Tu, t);   xd = F_dist*step(Td, t);
  Y(:,k) = y;  U(:,k) = u;  XD(:,k) = xd;

  mt  = step_metrics(t, y, r);                  % overshoot, rise time, 2% settling (shared helper)
  tl  = tl_fun(y - r, 0.05*r);  ts5  = tl + dt;  if tl >= t(end), ts5  = Inf; end
  tl  = tl_fun(xd, 0.05);       rec5 = tl + dt;  if tl >= t(end), rec5 = Inf; end
  tl  = tl_fun(xd, 0.02);       rec2 = tl + dt;  if tl >= t(end), rec2 = Inf; end
  [d_peak, i_pk] = max(abs(xd));

  % Phase margin: 180 deg + phase of L at the (last) gain crossover
  Lw  = squeeze(freqresp(L, w));  Lw = Lw(:);
  idx = find(abs(Lw(1:end-1)) > 1 & abs(Lw(2:end)) <= 1, 1, 'last');
  if isempty(idx), PM = NaN; wc = NaN;
  else, wc = w(idx); PM = mod(angle(Lw(idx))*180/pi + 360, 360) - 180; end

  R(k,:) = [mt.overshoot_pct, mt.rise_time, mt.settling_time, ts5, PM, ...
               max(abs(u)), d_peak, rec5, rec2, wc, t(i_pk), xd(end)];
end
iOS = 1; iTr = 2; iTs2 = 3; iTs5 = 4; iPM = 5; iF = 6; iDp = 7; iR5 = 8; iR2 = 9; iWc = 10; iTp = 11; iOff = 12;

% 3a. Design A in detail
Kp = gains(iA,1);  Ki = gains(iA,2);  Kd = gains(iA,3);
checks = {                                   % label | value | limit | rule
  'Overshoot [%]',            R(iA,iOS), spec.OS_max,   '<'
  'Rise time 10-90% [s]',     R(iA,iTr), spec.rise_max, '<'
  '5% settling time [s]',     R(iA,iTs5), spec.ts5_max, '<'
  'Phase margin [deg]',       R(iA,iPM), spec.PM_min,   '>'
  'Peak thrust [N]',          R(iA,iF),  spec.F_max,    '<'
  'Disturbance peak [m]',     R(iA,iDp), spec.dist_max, '<'
};
fprintf('--- 3. Spec check, Design A: Kp = %g, Ki = %g, Kd = %g ---\n', Kp, Ki, Kd);
n_fail = 0;
for k = 1:size(checks, 1)
  val = checks{k,2};  lim = checks{k,3};
  if strcmp(checks{k,4}, '<'), ok = val < lim; else ok = val > lim; end
  tag = 'PASS';
  if ~ok, tag = 'FAIL'; n_fail = n_fail + 1; end
  fprintf('%s  %-24s %10.3f   (need %s %g)\n', tag, checks{k,1}, val, checks{k,4}, lim);
end
fprintf('\nReported (not graded unless you set spec.t_recover):\n');
fprintf('  Disturbance %g N: peak %.3f m at t = %.1f s\n', F_dist, R(iA,iDp), R(iA,iTp));
fprintf('  Back within 5 cm after %.0f s, within 2 cm after %.0f s\n', R(iA,iR5), R(iA,iR2));
fprintf('  2%% settling of the 5 m step: %.1f s (the slow pole at -%.4f leaves a tail)\n', R(iA,iTs2), a);
fprintf('  Gain crossover %.3f rad/s (rise time is graded in the spec table above)\n', R(iA,iWc));
fprintf('  Peak thrust is the first value, Kp*r = %.0f N. Largest unsaturated step: %.2f m\n', Kp*r, F_max/Kp);
if ~isnan(spec.t_recover)
  if R(iA,iR5) <= spec.t_recover, tag = 'PASS'; else, tag = 'FAIL'; n_fail = n_fail + 1; end
  fprintf('%s  Recovery within 5 cm: %.0f s (need <= %g s)\n', tag, R(iA,iR5), spec.t_recover);
end
if n_fail == 0, disp('All graded specs met.'); else, fprintf('%d graded spec(s) not met.\n', n_fail); end

% 3b. All controllers side by side
fprintf('\n--- 3b. Step (%g m) and disturbance (F_dist) results, linear model ---\n', r);
fprintf('%-15s %7s %7s %8s %8s %6s | %8s | %9s %8s %8s\n', 'controller', ...
        'OS [%]', 'Tr [s]', 'Ts2 [s]', 'Ts5 [s]', 'PM [d]', 'peak F', 'dist pk m', 'rec5 [s]', 'rec2 [s]');
for k = 1:nC
  fprintf('%-15s %7.1f %7.1f %8.1f %8.1f %6.1f | %8.0f | %9.2f %8.1f %8.1f\n', names{k}, ...
          R(k,iOS), R(k,iTr), R(k,iTs2), R(k,iTs5), R(k,iPM), R(k,iF), R(k,iDp), R(k,iR5), R(k,iR2));
end
fprintf('(Inf means it did not settle / recover within the %g s window.)\n\n', t(end));

labels = {'overshoot', 'rise time', '5% settling', 'phase margin', 'peak thrust', 'disturbance peak'};
fprintf('--- Spec count (needs: OS < %g %%, rise < %g s, Ts5 < %g s, PM > %g deg, peak F < F_max, dist peak < %g m) ---\n', ...
        spec.OS_max, spec.rise_max, spec.ts5_max, spec.PM_min, spec.dist_max);
for k = 1:nC
  ok = [R(k,iOS) < spec.OS_max, R(k,iTr) < spec.rise_max, R(k,iTs5) < spec.ts5_max, R(k,iPM) > spec.PM_min, ...
        R(k,iF) < spec.F_max,   R(k,iDp) < spec.dist_max];
  fprintf('%-15s meets %d of %d.  Fails: %s\n', names{k}, sum(ok), numel(ok), strjoin(labels(~ok), ', '));
end

% 3c. Steady-state offset under the constant disturbance (final value theorem):
%   x_ss = lim s->0  s * X(s),   X(s) = s/den(s) * F_dist/s,   den = m s^3 + (d+Kd) s^2 + Kp s + Ki
%   Ki > 0 (PI, PID): x_ss = F_dist * 0/Ki = 0
%   Ki = 0 (P, PD):   den = s (m s^2 + (d+Kd) s + Kp), so x_ss = F_dist/Kp
fprintf('\n--- 3c. Steady-state offset under F_dist = %g N (x at t = %g s) ---\n', F_dist, t(end));
fprintf('%-15s %12s %14s\n', 'controller', 'offset [m]', 'theory [m]');
for k = 1:nC
  if gains(k,2) == 0, x_th = F_dist/gains(k,1); else, x_th = 0; end
  fprintf('%-15s %12.4f %14.4f\n', names{k}, R(k,iOff), x_th);
end
disp('P/PD keep an offset of F_dist/Kp; integral action (PI/PID) drives it to zero.');
disp('(A slow PI may still be on its way to zero at the end of the window.)');

%% 4. Nonlinear check: thrust limit and integrator windup (no disturbance)
% Same simulation as boat_sim.m: RK4, thrust clipped to +/- F_max, and
% anti-windup by clamping (the integral stops growing while saturated).
dtn = 0.05;  tn = (0:dtn:200)';  Nn = numel(tn);
fprintf('\n--- 4. Nonlinear (thrust limit %.0f N), no disturbance ---\n', F_max);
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
      if k == iA && r_cmd == 40
        if aw, trace_aw = Xn; else, trace_no = Xn; end
      end
    end
  end
end
disp('A peak thrust equal to F_max means the engine saturated. Compare anti-windup on vs off.');

%% 5. Figures (axis labels with units, legends, titles)
Kp = gains(iA,1);  Ki = gains(iA,2);  Kd = gains(iA,3);

% --- A: Design A ---
figure('Name', 'Command step');
try, set(gcf, 'Theme', 'light'); catch, end   % keep exported figures light in MATLAB's dark theme
h1 = plot(t, Y(:,iA), 'LineWidth', 1.5); hold on; xlim([0 40]);
ref_line(r); ref_line(1.05*r); ref_line(0.95*r);
% Rise-time markers: first times the response reaches 10% and 90% of r
t10 = t(find(Y(:,iA) >= 0.1*r, 1));   t90 = t(find(Y(:,iA) >= 0.9*r, 1));
h1b = plot([t10 t90], [0.1*r 0.9*r], 'ko', 'MarkerFaceColor', 'k');
xline(t10, ':k'); xline(t90, ':k');
text(t90 + 0.5, 0.5*r, sprintf('t_{10} = %.2f s\nt_{90} = %.2f s\nrise time = %.2f s', t10, t90, t90 - t10), ...
     'Color', 'k', 'VerticalAlignment', 'middle');
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
title(sprintf('%g m command: overshoot %.1f %%, rise %.1f s, 5%% settling %.1f s', r, R(iA,iOS), R(iA,iTr), R(iA,iTs5)));
legend([h1 h1b], sprintf('PID: Kp = %g, Ki = %g, Kd = %g', Kp, Ki, Kd), '10% and 90% points', 'Location', 'southeast');
print(fullfile(figdir, 'A1_step_response.png'), '-dpng', '-r150');

figure('Name', 'Thrust');
try, set(gcf, 'Theme', 'light'); catch, end
h2 = plot(t, U(:,iA)/1e3, 'LineWidth', 1.5); hold on; xlim([0 40]);
ref_line(F_max/1e3);
xlabel('Time [s]'); ylabel('Thrust F [kN]'); grid on;
title(sprintf('Thrust for the %g m command (peak %.2f kN, dashed = engine limit %.2f kN)', r, R(iA,iF)/1e3, F_max/1e3));
legend(h2, 'Thrust command', 'Location', 'northeast');
print(fullfile(figdir, 'A2_thrust.png'), '-dpng', '-r150');

figure('Name', 'Disturbance');
try, set(gcf, 'Theme', 'light'); catch, end
h3 = plot(t, XD(:,iA), 'LineWidth', 1.5); hold on; xlim([0 150]);
ref_line(spec.dist_max); ref_line(0.05);
xlabel('Time [s]'); ylabel('Position deviation x [m]'); grid on;
title(sprintf('%g N disturbance: peak %.2f m, within 5 cm after %.0f s', F_dist, R(iA,iDp), R(iA,iR5)));
legend(h3, 'Position deviation', 'Location', 'northeast');
print(fullfile(figdir, 'A3_disturbance.png'), '-dpng', '-r150');

figure('Name', 'Loop gain');
try, set(gcf, 'Theme', 'light'); catch, end
margin(L_all{iA}); grid on;
print(fullfile(figdir, 'A4_loopgain_margins.png'), '-dpng', '-r150');

figure('Name', 'Poles');
try, set(gcf, 'Theme', 'light'); catch, end
h5 = plot(real(cl_poles), imag(cl_poles), 'x', 'MarkerSize', 10, 'LineWidth', 2); hold on;
h6 = plot(-Ki/Kp, 0, 'o', 'MarkerSize', 8, 'LineWidth', 1.5);
plot([0 0], ylim, 'k:');
xlabel('Real part [1/s]'); ylabel('Imaginary part [rad/s]'); grid on;
title('Closed-loop poles (x) and command-response zero (o)');
legend([h5 h6], 'Closed-loop poles', 'Zero of r \rightarrow x', 'Location', 'northwest');
print(fullfile(figdir, 'A5_poles.png'), '-dpng', '-r150');

% --- B: comparison ---
% Fixed color per controller, so each one has the same color in every B figure.
cols = lines(nC);
iP = find(strcmp(names, 'P'));  iPD = find(strcmp(names, 'PD'));

% B1 leaves out P (Chris covers it) and draws PD as a dashed reference.
figure('Name', 'Step comparison');
try, set(gcf, 'Theme', 'light'); catch, end
hB1 = [];  lgB1 = {};
for k = setdiff(1:nC, iP)
  if k == iPD, ls = '--'; lg = 'PD (reference)'; else, ls = '-'; lg = names{k}; end
  hB1(end+1) = plot(t, Y(:,k), ls, 'Color', cols(k,:), 'LineWidth', 1.5); hold on; %#ok<SAGROW>
  lgB1{end+1} = lg; %#ok<SAGROW>
  % 10% and 90% points, colored like the curve
  j10 = find(Y(:,k) >= 0.1*r, 1);   j90 = find(Y(:,k) >= 0.9*r, 1);
  if ~isempty(j10) && ~isempty(j90) && t(j90) <= 150
    plot(t([j10 j90]), Y([j10 j90], k), 'o', 'Color', cols(k,:), 'MarkerFaceColor', cols(k,:), ...
         'HandleVisibility', 'off');
  end
end
xlim([0 150]);
ref_line(r);
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
title(sprintf('%g m position command, linear model (dots: 10%% and 90%% points)', r));
legend(hB1, lgB1, 'Location', 'southeast');
print(fullfile(figdir, 'B1_step_compare.png'), '-dpng', '-r150');

figure('Name', 'Disturbance comparison', 'Position', [100 100 900 380]);
try, set(gcf, 'Theme', 'light'); catch, end
subplot(1,2,1);
hB2 = zeros(1, nC);
for k = 1:nC
  hB2(k) = plot(t, XD(:,k), 'Color', cols(k,:), 'LineWidth', 1.5); hold on;
end
xlim([0 t(end)]);
% PI damped peaks far above the rest (about 26 m), so clip the y-axis to
% keep the other curves readable and say so in the title.
iPId = find(strcmp(names, 'PI damped'));
others = setdiff(1:nC, iPId);
y_top = 1.15*max(max(XD(:,others)));  y_bot = min(0, 1.15*min(min(XD(:,others))));
ylim([y_bot y_top]);
xlabel('Time [s]'); ylabel('Position deviation x [m]'); grid on;
title({sprintf('%g N disturbance, all controllers', F_dist), ...
       sprintf('(PI damped off scale: peak %.1f m)', R(iPId,iDp))});
legend(hB2, names, 'Location', 'northeast');
subplot(1,2,2);
plot(t, XD(:,iA), 'LineWidth', 1.5); hold on; xlim([0 150]);
ref_line(spec.dist_max); ref_line(0.05);
xlabel('Time [s]'); ylabel('Position deviation x [m]'); grid on;
title(sprintf('%s (dashed: %g m spec, 5 cm band)', names{iA}, spec.dist_max));
print(fullfile(figdir, 'B2_disturbance_compare.png'), '-dpng', '-r150');

figure('Name', 'Thrust comparison');
try, set(gcf, 'Theme', 'light'); catch, end
plot(t, U/1e3, 'LineWidth', 1.5); hold on; xlim([0 40]);
ref_line(F_max/1e3);
xlabel('Time [s]'); ylabel('Thrust F [kN]'); grid on;
title(sprintf('Thrust for the %g m command (dashed = engine limit %.2f kN)', r, F_max/1e3));
legend(names, 'Location', 'northeast');
print(fullfile(figdir, 'B3_thrust_compare.png'), '-dpng', '-r150');

figure('Name', 'Windup');
try, set(gcf, 'Theme', 'light'); catch, end
h1 = plot(tn, trace_aw, 'LineWidth', 1.5); hold on;
h2 = plot(tn, trace_no, '--', 'LineWidth', 1.5);
xlim([0 100]); ref_line(40);
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
title(sprintf('%s, 40 m command, thrust limited: windup', names{iA}));
legend([h1 h2], 'anti-windup on', 'anti-windup off', 'Location', 'southeast');
print(fullfile(figdir, 'B4_windup_PID.png'), '-dpng', '-r150');
fprintf('\nFigures saved to %s\n', figdir);
