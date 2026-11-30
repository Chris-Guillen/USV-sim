%% Chris: planar 3-DOF linear model (surge, sway, yaw) of the GARC USV
% Oh B-Rudder (MAE 3260 final group work).
%
% WHY this file: chris_position_ss.m treats the boat as a point moving
% forward (surge only), and chris_lateral_ss.m tracks heading and sideways
% position but ignores the hull sliding sideways (sway). Here the boat is a
% rigid body in the plane with all three motions at once:
%
%   surge u : forward/backward speed change   (thrust F)
%   sway  v : sideways sliding of the hull    (wind/current side force)
%   yaw   r : turning rate                    (rudder delta, gust moment)
%
% It is still LINEAR: small perturbations about driving straight along the
% x axis at cruise speed U, same small-angle idea as the lateral model.
% Section 6 checks that against a nonlinear version.
%
% No curved-path following here (that is Chris's longer-term work).
% Run section by section (Ctrl+Enter in MATLAB). Figures go to ./figures.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'shared'));
if exist('OCTAVE_VERSION', 'builtin'), pkg load control; end
figdir = fullfile(here, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

p  = params();
U  = p.v_cru;  m = p.m;  d = p.d;  d_v = p.d_v;
Kn = p.K_yaw;  Tn = p.T_yaw;  Iz = p.Iz;
fprintf('U = %.1f m/s, m = %.0f kg, d = %.0f, d_v = %.0f N*s/m (assumed), Iz = %.0f\n', U, m, d, d_v, Iz);

%% 1. Coordinates
% World frame: X along the desired line, Y to the RIGHT (starboard).
% Body frame: moves with the boat; u forward, v to the right, r = psi'.
% Linear states are perturbations from "cruising straight at U":
%   x   = X - U*t   along-track error (ahead of the cruise point) [m]
%   y   = Y         cross-track error (right of the line)          [m]
%   psi = heading error                                           [rad]
%   u   = surge speed minus U                                     [m/s]
%   v   = sway speed (sideways slide)                             [m/s]
%   r   = yaw rate                                                [rad/s]

%% 2. Nonlinear equations, then linearise
% Kinematics (rotate body velocities into the world frame):
%   X' = (U+u) cos(psi) - v sin(psi)
%   Y' = (U+u) sin(psi) + v cos(psi)
%   psi' = r
% For small psi, u, v:  cos ~ 1, sin ~ psi, and products of two small
% things (u*psi, v*psi) are dropped:
%   x' = u                 (cos(psi) - 1 is second order)
%   y' = U*psi + v         (the lateral model had only U*psi)
%   psi' = r
%
% Dynamics (Newton in the body frame, linear damping):
%   surge:  m u' = -d u + F + F_x                   (same as chris_position_ss)
%   sway:   m v' = -d_v v + Y_delta*delta + F_y      (NEW)
%   yaw:    T r' + r = K delta + (T/Iz) M_z          (same Nomoto model)
%
% Simplifications (say these in the report):
%  - The rigid-body term m*U*r in sway is assumed cancelled by the hull's
%    hydrodynamic sway-yaw coupling (Y_r ~ m*U), and the sway->yaw moment
%    N_v is ignored. That keeps the yaw equation exactly the Nomoto model
%    the rest of the group uses.
%  - Added mass is ignored (m used for sway too).
%  - Y_delta: the rudder sits at the stern, about L/2 behind the centre.
%    To make the yaw moment N_delta = K*Iz/T it must push the stern LEFT
%    when it turns the bow RIGHT, so Y_delta = -N_delta/(L/2).
N_delta = Kn*Iz/Tn;            % [N*m/rad] rudder yaw moment per radian
Y_delta = -N_delta/(p.L/2);    % [N/rad]   rudder side force per radian
fprintf('Rudder: N_delta = %.0f N*m/rad, Y_delta = %.0f N/rad\n\n', N_delta, Y_delta);

%% 3. State-space form   xs' = A xs + B u_c + E w
%   xs  = [x; y; psi; u; v; r]
%   u_c = [F; delta]            (controls: thrust change, rudder)
%   w   = [F_x; F_y; M_z]       (disturbances: forward push, side push, yaw moment)
A = [0 0 0   1     0       0;     % x'   = u
     0 0 U   0     1       0;     % y'   = U psi + v
     0 0 0   0     0       1;     % psi' = r
     0 0 0  -d/m   0       0;     % u'
     0 0 0   0    -d_v/m   0;     % v'
     0 0 0   0     0      -1/Tn]; % r'
B = [0    0;
     0    0;
     0    0;
     1/m  0;
     0    Y_delta/m;
     0    Kn/Tn];
E = [0    0    0;
     0    0    0;
     0    0    0;
     1/m  0    0;
     0    1/m  0;
     0    0    1/Iz];
iS = [1 4];          % surge states  (x, u)
iL = [2 3 5 6];      % lateral states (y, psi, v, r)

% KEY RESULT: in the linear model the forward and sideways motions do not
% touch each other. A, B and E are block diagonal once the states are
% grouped as surge (x,u) and lateral (y,psi,v,r). That is WHY the separate
% 1-D surge model and the lateral model were fair: coupling only appears
% through the second-order terms dropped in section 2.
fprintf('Coupling blocks of A (should be all zero): %g %g\n', ...
        norm(A(iS, iL)), norm(A(iL, iS)));
fprintf('Coupling in B: thrust->lateral %g, rudder->surge %g\n', norm(B(iL,1)), norm(B(iS,2)));
fprintf('open-loop poles: %s\n', mat2str(eig(A)', 3));
fprintf('rank(ctrb) = %d (need 6)\n\n', rank(ctrb(A, B)));

%% 4. Controller: reuse the designs you already have
% Surge: the PD from chris_position_ss.m, derivative on the measured speed
%   F = Kp*(x_ref - x) - Kd*u
Kp = 500;
Kd = 2*0.7*sqrt(Kp*m) - d;
% Lateral: the rudder gains from chris_lateral_ss.m (same pole choice),
% with no feedback on v. The question is how well a design that ignored
% sway works once sway is in the model.
wn = 0.5;  zeta = 0.8;  p3 = -1.2;
cp = real(poly([-zeta*wn + 1i*wn*sqrt(1-zeta^2), -zeta*wn - 1i*wn*sqrt(1-zeta^2), p3]));
k_r = (Tn*cp(2) - 1)/Kn;  k_psi = Tn*cp(3)/Kn;  k_y = Tn*cp(4)/(Kn*U);
fprintf('Surge PD: Kp = %g N/m, Kd = %.0f N*s/m\n', Kp, Kd);
fprintf('Rudder:   k_y = %.4f, k_psi = %.3f, k_r = %.3f, k_v = 0\n', k_y, k_psi, k_r);

%   u_c = -Kfb*xs + Kref*x_ref
Kfb  = [Kp 0   0     Kd 0 0;
        0  k_y k_psi 0  0 k_r];
Kref = [Kp; 0];
Acl  = A - B*Kfb;
fprintf('closed-loop poles: %s\n', mat2str(eig(Acl)', 3));
% Surge poles = the PD poles exactly (no coupling). The lateral poles move
% a little from the lateral model's (-0.4 +/- 0.3i, -1.2) because the rudder
% now also pushes the stern sideways (Y_delta), a second path
% rudder -> sway -> cross-track that the lateral design did not know about.
% They stay well damped, so the old gains still work.
fprintf('open-loop sway pole -d_v/m = %.3f 1/s\n\n', -d_v/m);

Cout = [eye(6); -Kfb];                   % outputs: 6 states, then F, delta
sys_w   = ss(Acl, E,    Cout, 0);        % disturbances -> outputs
sys_ref = ss(Acl, B*Kref, Cout, 0);      % x_ref -> outputs
t = linspace(0, 60, 3001)';

%% 5. Compare with the lateral-only model: a side gust
% A gust from the left: side force F_y = F_dist on the hull, applied a
% quarter-length ahead of centre, so it also makes a yaw moment F_y*L/4.
% The lateral model (chris_lateral_ss.m) has no sway, so it only sees the
% yaw moment. The 3-DOF model also lets the hull slide sideways.
F_y = p.F_dist;  M_z = F_y*p.L/4;
w = [0*t, F_y + 0*t, M_z + 0*t];
Y3 = lsim(sys_w, w, t);

% Lateral-only model, same gains (states y, psi, r)
A_lat = [0 U 0; 0 0 1; 0 0 -1/Tn];  B_lat = [0; 0; Kn/Tn];
K_lat = [k_y k_psi k_r];
Ylat  = lsim(ss(A_lat - B_lat*K_lat, [0;0;1/Iz], [eye(3); -K_lat], 0), M_z + 0*t, t);

% Open loop (no control) 3-DOF, for scale
Yol = lsim(ss(A, E, eye(6), 0), w, t);

fprintf('Side gust F_y = %.0f N + M_z = %.0f N*m:\n', F_y, M_z);
fprintf('  no control        : y(60 s) = %.0f m\n', Yol(end,2));
fprintf('  lateral-only model: y offset = %.2f m, rudder %.1f deg\n', Ylat(end,1), rad2deg(Ylat(end,4)));
fprintf('  3-DOF model       : y offset = %.2f m, rudder %.1f deg, sway v = %.2f m/s, heading %.1f deg\n', ...
        Y3(end,2), rad2deg(Y3(end,8)), Y3(end,5), rad2deg(Y3(end,3)));
fprintf('  along-track x stays %.1e m (no coupling, as predicted)\n\n', max(abs(Y3(:,1))));

figure('Name', '3-DOF vs lateral', 'Position', [100 100 1000 380]);
subplot(1,3,1);
plot(t, Ylat(:,1), 'b--', t, Y3(:,2), 'r', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Cross-track y [m]'); title('Side gust: cross-track');
legend('lateral model (no sway)', '3-DOF (with sway)', 'Location', 'southeast');
subplot(1,3,2);
plot(t, rad2deg(Ylat(:,2)), 'b--', t, rad2deg(Y3(:,3)), 'r', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Heading \psi [deg]'); title('Heading');
subplot(1,3,3);
plot(t, Y3(:,5), 'r', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Sway v [m/s]'); title('Sideways slide (3-DOF only)');
print(fullfile(figdir, '10_planar_vs_lateral.png'), '-dpng', '-r150');

%% 6. Everything at once, linear vs nonlinear, seen from above
% Scenario: cruising at U, the boat is told to move 3 m ahead (surge step),
% a wave knocks the bow 5 deg right, and the left-side gust from section 5
% switches on. The linear model predicts this as a sum of separate
% responses. The nonlinear sim uses the exact kinematics of section 2 plus
% the thrust limit (0..F_max total) and the +/-30 deg rudder limit.
x_ref = 3;
x0 = [0; 0; deg2rad(5); 0; 0; 0];
Ylin = lsim(sys_w, w, t, x0) + x_ref*step(sys_ref, t);

dt = 0.005;  tN = (0:dt:60)';
F0 = d*U;                                   % thrust needed to cruise at U
clipv = @(v, lo, hi) max(lo, min(hi, v));
s_ = [0; 0; x0(3); U; 0; 0];                % [X; Y; psi; u_total; v; r]
S  = zeros(numel(tN), 8);
for k = 1:numel(tN)
  X = s_(1); Yw = s_(2); psi = s_(3); us = s_(4); v = s_(5); r = s_(6);
  xs  = [X - U*tN(k); Yw; psi; us - U; v; r];   % perturbation states for the controller
  uc  = -Kfb*xs + Kref*x_ref;
  Ftot  = clipv(F0 + uc(1), 0, p.F_max);       % engine only pushes forward, up to F_max
  delta = clipv(uc(2), -p.delta_max, p.delta_max);
  S(k,:) = [s_' Ftot delta];
  ds = [us*cos(psi) - v*sin(psi);
        us*sin(psi) + v*cos(psi);
        r;
        (-d*us + Ftot)/m;
        (-d_v*v + Y_delta*delta + F_y)/m;
        (-r + Kn*delta)/Tn + M_z/Iz];
  s_ = s_ + dt*ds;
end
xN = S(:,1) - U*tN;   yN = S(:,2);
xL = interp1(t, Ylin(:,1), tN);  yL = interp1(t, Ylin(:,2), tN);
fprintf('Combined (3 m ahead + 5 deg kick + side gust):\n');
fprintf('  max |x| difference linear vs nonlinear = %.3f m\n', max(abs(xN - xL)));
fprintf('  max |y| difference linear vs nonlinear = %.3f m\n', max(abs(yN - yL)));
fprintf('  peak thrust %.0f N (limit %.0f), peak rudder %.1f deg\n', max(S(:,7)), p.F_max, rad2deg(max(abs(S(:,8)))));
mX = step_metrics(t, Ylin(:,1), x_ref);
fprintf('  surge step (linear): OS %.1f %%, Ts(2%%) %.1f s (chris_position_ss: 2.5 %%, 10.6 s, it filters the derivative)\n\n', ...
        mX.overshoot_pct, mX.settling_time);

figure('Name', 'Planar, top view', 'Position', [100 100 1000 420]);
subplot(2,1,1);
plot(S(:,1), yN, 'r', 'LineWidth', 1.6); hold on;
plot(U*tN + xL, yL, 'b--', 'LineWidth', 1.2);
plot([0 U*20], [0 0], 'k:');
set(gca, 'YDir', 'reverse');   % Y to the right of travel = down the page
grid on; xlim([0 U*20]); ylim([-1 5]);
xlabel('X along the line [m]'); ylabel('Y [m] (right)');
title('Top view of the path, first 20 s (Y axis stretched)');
legend('nonlinear 3-DOF', 'linear 3-DOF', 'desired line', 'Location', 'southeast');
subplot(2,2,3);
plot(tN, xN, 'r', tN, xL, 'b--', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Along-track x [m]'); title('Forward position (3 m step)');
subplot(2,2,4);
plot(tN, yN, 'r', tN, yL, 'b--', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Cross-track y [m]'); title('Sideways position');
print(fullfile(figdir, '11_planar_top_view.png'), '-dpng', '-r150');
