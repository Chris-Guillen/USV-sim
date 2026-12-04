%% Chris: left/right perturbation control (cross-track + heading), linear
% Oh B-Rudder (MAE 3260 final group work).
%
% The boat is driving straight along a line (the x axis) at cruise speed U.
% Something pushes it a little left or right: a wave knocks the bow over, a
% gust puts a yaw moment on it, or a side current drifts it sideways. This
% script builds a LINEAR state-space model of those small sideways
% perturbations and designs a rudder controller that pulls the boat back
% onto the line. It is compared against doing nothing (rudder centred).
%
% Scope: small perturbations about straight-line travel only. Curved-path
% following is NOT in here (that needs a moving reference / nonlinear
% model). Section 7 checks that the perturbations really are small enough
% for the linear model to be trusted.
%
% Note: heading block diagrams are Andy's section. This file uses the same
% Nomoto heading model from shared/params.m but is Chris's cross-track
% (sideways position) design, which wraps a position loop around heading.
%
% Run section by section (Ctrl+Enter in MATLAB). Figures go to ./figures.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'shared'));          % params.m, step_metrics.m, ref_line.m
if exist('OCTAVE_VERSION', 'builtin'), pkg load control; end
figdir = fullfile(here, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

p  = params();
U  = p.v_cru;     % forward speed we linearise about [m/s]
Kn = p.K_yaw;     % Nomoto gain [1/s]: steady yaw rate per radian of rudder
Tn = p.T_yaw;     % Nomoto time constant [s]: how fast yaw rate responds
fprintf('U = %.1f m/s, Nomoto K = %.2f 1/s, T = %.2f s, Iz = %.0f kg*m^2\n', U, Kn, Tn, p.Iz);

%% 1. Coordinates and sign convention
% Looking down on the boat, x points along the desired line, y points to
% the RIGHT (starboard). Heading psi is measured from the line, positive =
% bow turned to the right. Rudder delta positive = turns the boat right.
%   y   = cross-track error (how far right of the line)   [m]
%   psi = heading error                                  [rad]
%   r   = yaw rate = psi'                                [rad/s]
% "Left" perturbations are just negative numbers in the same model.

%% 2. Equations of motion, and where the linearisation happens
% Kinematics (exact):     y'   = U*sin(psi) + v_c
% Heading:                psi' = r
% Yaw (Nomoto, 1st order): T*r' + r = K*delta  (+ disturbance moment)
%
% LINEARISE: for small psi, sin(psi) ~ psi. This is the only nonlinearity,
% and it is why the perturbations have to stay small. At psi = 10 deg the
% error of this approximation is only 0.5%.
%   y' = U*psi + v_c
%
% Disturbances (two inputs, both can be left or right):
%   v_c = side current that drifts the boat sideways [m/s]
%   M_d = yaw moment from a gust/wave on the bow       [N*m]
% A moment adds M_d/Iz to the yaw acceleration r'.
%
% Simplification: we ignore the hull's own sway velocity (the Nomoto model
% lumps sway into K and T). A side current still moves the boat sideways
% through v_c, so the "left/right push" is in the model.

%% 3. State-space form  x' = A x + B delta + E w,   x = [y; psi; r]
A = [0  U   0;
     0  0   1;
     0  0  -1/Tn];
B = [0; 0; Kn/Tn];                  % rudder input
E = [1  0;                          % w = [v_c; M_d]
     0  0;
     0  1/p.Iz];
C = eye(3);                         % look at all three states

% Open loop: one pole at -1/T and TWO at the origin. Two integrators means
% a heading error turns into a sideways drift that grows without limit.
fprintf('open-loop poles: %s\n', mat2str(eig(A)', 3));

% Rudder -> cross-track transfer function (compare with Laya/Andy):
%   Y(s)/delta(s) = U*K / ( s^2 (T s + 1) )
s = tf('s');
G_y = U*Kn/(s^2*(Tn*s + 1));
G_y_ss = tf(ss(A, B, [1 0 0], 0));
disp('Rudder -> cross-track, from state space:'); G_y_ss
disp('Rudder -> cross-track, by hand:');           G_y

% Controllability: can the rudder alone move all three states? rank must be 3.
fprintf('rank(ctrb) = %d (need 3)\n\n', rank(ctrb(A, B)));

%% 4. Controller: full state feedback  delta = -(k_y*y + k_psi*psi + k_r*r)
% WHY state feedback: we measure y (GPS), psi (compass) and r (gyro), so
% we can feed all three back. Read it like the PD design from the surge
% script:
%   k_y   acts like the P gain on sideways position,
%   k_psi acts like the D gain (since y' = U*psi, heading IS the rate of y),
%   k_r   adds yaw damping so the heading itself doesn't oscillate.
%
% Closed-loop characteristic polynomial (by hand, put delta into A):
%   T s^3 + (1 + K k_r) s^2 + K k_psi s + K U k_y = 0
% Each gain sets exactly one coefficient, so we can choose the poles we want
% and solve for the gains. place() does the same thing numerically.
%
% Pole choice: a dominant pair with wn = 0.5 rad/s, zeta = 0.8 (little
% overshoot, settles in ~9 s), plus a faster real pole at -1.2 rad/s so the
% yaw loop is quicker than the position loop.
% TRADE-OFF: faster poles -> bigger gains -> smaller steady offset in
% section 6, but more rudder. Try wn = 0.4 or 0.6 and compare the printout.
wn = 0.5;  zeta = 0.8;  p3 = -1.2;
poles_des = [-zeta*wn + 1i*wn*sqrt(1 - zeta^2), ...
             -zeta*wn - 1i*wn*sqrt(1 - zeta^2), p3];
char_des  = real(poly(poles_des));         % s^3 + a2 s^2 + a1 s + a0
% Match  T*(s^3 + a2 s^2 + a1 s + a0)  to the polynomial above:
k_r   = (Tn*char_des(2) - 1)/Kn;
k_psi =  Tn*char_des(3)/Kn;
k_y   =  Tn*char_des(4)/(Kn*U);
Kfb   = [k_y, k_psi, k_r];
Kfb_place = place(A, B, poles_des);        % should be the same numbers
fprintf('gains by hand: k_y = %.4f rad/m, k_theta = %.3f, k_thetadot = %.3f s\n', Kfb);
fprintf('gains place(): %s\n', mat2str(Kfb_place, 4));
fprintf('  (k_y in deg of rudder per metre: %.2f deg/m)\n\n', rad2deg(k_y));

Acl = A - B*Kfb;
fprintf('closed-loop poles: %s\n\n', mat2str(eig(Acl)', 3));

% Systems used below: outputs [y; psi; r; delta]
Cout = [eye(3); -Kfb];
sys_open = ss(A,   E, [eye(3); zeros(1,3)], 0);  % rudder held at 0
sys_cl   = ss(Acl, E, Cout, 0);
t = linspace(0, 60, 3001)';

%% 5. Perturbation 1: a wave knocks the bow 5 deg right (and left)
% Modelled as an initial heading error psi(0) = +/-5 deg, i.e. an impulse
% in yaw. Uncontrolled: the heading error stays, so the boat drives off at
% an angle and y grows forever (about U*sin(5 deg) = 1 m every second).
% Controlled: the rudder turns back, y peaks and returns to zero.
psi0 = deg2rad(5);
x0R = [0;  psi0; 0];  x0L = -x0R;
xoR = initial(sys_open, x0R, t);    % columns: y, psi, r, delta
xcR = initial(sys_cl,   x0R, t);
xcL = initial(sys_cl,   x0L, t);
dR = xcR(:,4);  dL = xcL(:,4);

figure('Name', 'Heading kick', 'Position', [100 100 1000 380]);
subplot(1,3,1);
plot(t, xoR(:,1), 'k--', t, xcR(:,1), 'b', t, xcL(:,1), 'r', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Cross-track y [m]  (+ = right)');
title('Cross-track error'); legend('no control (right kick)', 'control, right kick', 'control, left kick', 'Location', 'northwest');
ylim([-10 10]);
subplot(1,3,2);
plot(t, rad2deg(xoR(:,2)), 'k--', t, rad2deg(xcR(:,2)), 'b', t, rad2deg(xcL(:,2)), 'r', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Heading \theta [deg]'); title('Heading error');
subplot(1,3,3);
plot(t, rad2deg(dR), 'b', t, rad2deg(dL), 'r', 'LineWidth', 1.4); hold on;
plot(t([1 end]),  rad2deg(p.delta_max)*[1 1], 'k:', t([1 end]), -rad2deg(p.delta_max)*[1 1], 'k:');
grid on; xlabel('Time [s]'); ylabel('Rudder \psi [deg]'); title('Rudder command (limit dotted)');
print(fullfile(figdir, '06_lateral_heading_kick.png'), '-dpng', '-r150');

i = find(abs(xcR(:,1)) > 0.05*max(abs(xcR(:,1))), 1, 'last');
fprintf('Heading kick 5 deg: no control y(60 s) = %.0f m;  control peak |y| = %.2f m, back within 5%% by %.1f s\n', ...
        xoR(end,1), max(abs(xcR(:,1))), t(i));
fprintf('                    peak rudder = %.1f deg (limit %.0f)\n\n', rad2deg(max(abs(dR))), rad2deg(p.delta_max));

%% 6. Perturbation 2: a steady push (step disturbances), left and right
% (a) Yaw moment from a crosswind on the bow. Size it from the shared
%     F_dist = 200 N acting a quarter-length ahead of the centre: M = F*L/4.
% (b) A side current v_c = 0.2 m/s.
% With pure state feedback there is a steady offset, just like P/PD in the
% surge model: at steady state the rudder must hold a constant angle to
% cancel the push, and the only state that can ask for that is y. The
% offset is (equivalent rudder)/k_y. Integral action (Isaac's PI/PID idea)
% would remove it.
M_d = p.F_dist*p.L/4;          % [N*m]
v_c = 0.2;                     % [m/s]
[yoM] = lsim(sys_open, [0*t,  M_d + 0*t], t);
[ycM] = lsim(sys_cl,   [0*t,  M_d + 0*t], t);
[ycMl]= lsim(sys_cl,   [0*t, -M_d + 0*t], t);
[yoV] = lsim(sys_open, [v_c + 0*t, 0*t], t);
[ycV] = lsim(sys_cl,   [v_c + 0*t, 0*t], t);
[ycVl]= lsim(sys_cl,   [-v_c + 0*t, 0*t], t);

% Predicted steady offsets (final value theorem on the closed loop):
off_M = -[1 0 0 0]*(Cout*(Acl\E(:,2)))*M_d;
off_V = -[1 0 0 0]*(Cout*(Acl\E(:,1)))*v_c;
fprintf('Gust moment M_d = %.0f N*m: no control y(60 s) = %.0f m;  control offset = %.2f m, rudder held at %.1f deg\n', ...
        M_d, yoM(end,1), off_M, rad2deg(ycM(end,4)));
fprintf('Side current v_c = %.1f m/s: no control y(60 s) = %.0f m;  control offset = %.2f m, heading held at %.1f deg\n\n', ...
        v_c, yoV(end,1), off_V, rad2deg(ycV(end,2)));

figure('Name', 'Steady push', 'Position', [100 100 900 380]);
subplot(1,2,1);
plot(t, yoM(:,1), 'k--', t, ycM(:,1), 'b', t, ycMl(:,1), 'r', 'LineWidth', 1.4); grid on; hold on;
ylim([-4 4]); ref_line(off_M); ref_line(-off_M);
xlabel('Time [s]'); ylabel('Cross-track y [m]');
title(sprintf('Gust yaw moment %.0f N m', M_d));
legend('no control (right push)', 'control, right', 'control, left', 'Location', 'southwest');
subplot(1,2,2);
plot(t, yoV(:,1), 'k--', t, ycV(:,1), 'b', t, ycVl(:,1), 'r', 'LineWidth', 1.4); grid on; hold on;
ylim([-4 4]); ref_line(off_V); ref_line(-off_V);
xlabel('Time [s]'); ylabel('Cross-track y [m]');
title(sprintf('Side current %.1f m/s', v_c));
print(fullfile(figdir, '07_lateral_steady_push.png'), '-dpng', '-r150');

%% 7. Return-to-line metrics, and is it still linear?
% (a) Step metrics: start 2 m off the line (left), how does it come back?
%     Same dynamics as commanding a 2 m sidestep, so step_metrics applies.
y_off = 2;
T_ref = ss(Acl, B*k_y, Cout, 0);     % y_ref -> outputs (delta = -K x + k_y*y_ref)
yr = y_off*step(T_ref, t);
mY = step_metrics(t, yr(:,1), y_off);
fprintf('2 m return-to-line: OS = %.1f %%, Tr = %.2f s, Ts(2%%) = %.1f s, peak rudder %.1f deg, peak heading %.1f deg\n', ...
        mY.overshoot_pct, mY.rise_time, mY.settling_time, rad2deg(max(abs(yr(:,4)))), rad2deg(max(abs(yr(:,2)))));

% (b) Linearity check: simulate the TRUE kinematics y' = U*sin(psi) with
%     the rudder saturated at +/-30 deg, and compare with the linear model.
%     If the curves sit on top of each other, the small-angle model holds.
sat = @(d) max(-p.delta_max, min(p.delta_max, d));
f_nl = @(tt, x) [U*sin(x(2)); x(3); (-x(3) + Kn*sat(-Kfb*x))/Tn];
[t_nl, x_nl] = ode45(f_nl, t, x0R);
err = max(abs(x_nl(:,1) - xcR(:,1)));
fprintf('Linear vs nonlinear (5 deg kick): max |y difference| = %.3f m (peak |y| = %.2f m)\n', err, max(abs(xcR(:,1))));

% Big kick to show where linear breaks: 60 deg. sin(60 deg) is 17% below
% 60 deg in radians, and the rudder hits its limit.
kick_big = 60;
x0big = [0; deg2rad(kick_big); 0];
xlin_big = initial(sys_cl, x0big, t);
[~, x_nl_big]    = ode45(f_nl, t, x0big);
fprintf('Linear vs nonlinear (%d deg kick): max |y difference| = %.2f m\n\n', kick_big, max(abs(x_nl_big(:,1) - xlin_big(:,1))));

figure('Name', 'Linear check', 'Position', [100 100 900 380]);
subplot(1,2,1);
plot(t, xcR(:,1), 'b', t_nl, x_nl(:,1), 'c--', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Cross-track y [m]'); title('5 deg kick: linear vs nonlinear');
legend('linear model', 'sin(\theta) + rudder limit', 'Location', 'northeast');
subplot(1,2,2);
plot(t, xlin_big(:,1), 'b', t, x_nl_big(:,1), 'c--', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Cross-track y [m]'); title(sprintf('%d deg kick: linear model drifts', kick_big));
legend('linear model', 'sin(\theta) + rudder limit', 'Location', 'northeast');
print(fullfile(figdir, '08_lateral_linear_check.png'), '-dpng', '-r150');

%% 8. Actuator limits: rudder saturation AND rudder rate limit
% WHY: the linear design assumes the rudder can jump to any angle
% instantly. The real rudder (a) stops at +/- delta_max = 30 deg
% (SATURATION) and (b) can only swing so fast, delta_rate deg/s
% (RATE LIMIT; 10 deg/s is an assumption in params.m, check it).
% Neither is linear, so we keep the linear model as the DESIGN tool and
% check the limits in simulation, exactly like boat_sim.m does for thrust.
%
% Actuator model used below (rudder angle delta is now a 4th state):
%   1. controller asks for     delta_cmd = -Kfb*[y; psi; r]
%   2. saturation clips it:    delta_sat = clip(delta_cmd, +/-delta_max)
%   3. the rudder servo chases delta_sat quickly (time constant tau_s), but
%      its speed is clipped:  delta' = clip((delta_sat - delta)/tau_s, +/-delta_rate)
% No anti-windup is needed: this controller has no integrator to wind up.
%
% Integration: plain forward Euler with a small step (dt = 5 ms). The boat
% dynamics are ~1 s, so this is accurate and easy to read line by line.
tau_s = 0.05;                              % servo time constant [s]
dt    = 0.005;  tE = (0:dt:60)';
clipv = @(v, lim) max(-lim, min(lim, v));

% Three versions of the same controller:
%   'none'  : no limits, sin(psi) ~ psi        -> the linear design prediction
%   'sat'   : +/-30 deg limit only, true sin(psi)
%   'both'  : +/-30 deg limit + rate limit, true sin(psi)
cases  = {'none', 'sat', 'both'};
labels = {'no limits (linear design)', 'saturation only', 'saturation + rate limit'};

% Scenario where the limits matter: a big left/right upset, the boat is
% knocked 20 deg off heading AND 10 m right of the line. The controller
% initially asks for more than 30 deg of rudder.
% (For the small 5 deg kick of section 5 the rudder only needs 6 deg, so
% the limits barely change anything; printed below as a check.)
scen = {[10; deg2rad(20); 0], 'big upset (10 m, 20 deg)'; ...
        x0R,                  'small kick (5 deg)'};

res = struct();
for j = 1:size(scen, 1)
  for c = 1:numel(cases)
    x = scen{j,1};  delta = 0;               % rudder starts centred
    X = zeros(numel(tE), 4);
    for k = 1:numel(tE)
      dcmd = -Kfb*x;
      switch cases{c}
        case 'none'                          % ideal rudder, linear kinematics
          delta = dcmd;  ydot = U*x(2);
        case 'sat'                           % clip angle, rudder moves instantly
          delta = clipv(dcmd, p.delta_max);  ydot = U*sin(x(2));
        case 'both'                          % clip angle, then clip speed
          dsat  = clipv(dcmd, p.delta_max);
          delta = delta + dt*clipv((dsat - delta)/tau_s, p.delta_rate);
          ydot  = U*sin(x(2));
      end
      X(k,:) = [x' delta];
      xdot = [ydot; x(3); (-x(3) + Kn*delta)/Tn];
      x = x + dt*xdot;
    end
    res(j,c).X = X;
    % Metrics: peak |y| after the start, and time to get back within 0.5 m
    out = find(abs(X(:,1)) > 0.5, 1, 'last');
    if isempty(out), ts = 0; elseif out == numel(tE), ts = Inf; else, ts = tE(out+1); end
    res(j,c).peak_y  = max(abs(X(:,1)));
    res(j,c).t_back  = ts;
    res(j,c).peak_d  = rad2deg(max(abs(X(:,4))));
    res(j,c).peak_psi= rad2deg(max(abs(X(:,2))));
  end
end

for j = 1:size(scen, 1)
  fprintf('Actuator limits, %s:\n', scen{j,2});
  fprintf('  %-28s %10s %15s %15s %14s\n', '', 'peak|y| m', 'peak|theta| deg', 'peak|psi| deg', 'within 0.5 m by');
  for c = 1:numel(cases)
    r_ = res(j,c);
    fprintf('  %-28s %10.2f %15.1f %15.1f %12.1f s\n', labels{c}, r_.peak_y, r_.peak_psi, r_.peak_d, r_.t_back);
  end
end
fprintf('\n');

% Reading the table: saturation alone barely matters here (the rudder is
% only pinned at 30 deg for a split second). The RATE limit matters more:
% the rudder lags the command, so the boat overshoots further. If that is a
% problem, slow the poles in section 4 (smaller wn) so the controller asks
% for gentler rudder motion.

% Plot the big-upset scenario: y, heading, rudder for all three versions.
cols = {'k--', 'b', 'r'};
figure('Name', 'Actuator limits', 'Position', [100 100 1000 380]);
for c = 1:numel(cases)
  X = res(1,c).X;
  subplot(1,3,1); plot(tE, X(:,1), cols{c}, 'LineWidth', 1.4); hold on;
  subplot(1,3,2); plot(tE, rad2deg(X(:,2)), cols{c}, 'LineWidth', 1.4); hold on;
  subplot(1,3,3); plot(tE, rad2deg(X(:,4)), cols{c}, 'LineWidth', 1.4); hold on;
end
subplot(1,3,1); grid on; xlim([0 30]); xlabel('Time [s]'); ylabel('Cross-track y [m]');
title(scen{1,2}); legend(labels, 'Location', 'northeast');
subplot(1,3,2); grid on; xlim([0 30]); xlabel('Time [s]'); ylabel('Heading \theta [deg]'); title('Heading error');
subplot(1,3,3); grid on; xlim([0 30]); xlabel('Time [s]'); ylabel('Rudder \psi [deg]');
plot([0 30],  rad2deg(p.delta_max)*[1 1], 'k:', [0 30], -rad2deg(p.delta_max)*[1 1], 'k:');
title(sprintf('Rudder (limit \\pm%.0f deg, %.0f deg/s)', rad2deg(p.delta_max), rad2deg(p.delta_rate)));
print(fullfile(figdir, '09_lateral_actuator_limits.png'), '-dpng', '-r150');
