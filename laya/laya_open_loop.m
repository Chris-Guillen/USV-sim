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
% Free-body diagrams: see figures/ (surge = side view, yaw = top view).
%
% SURGE (thrust F -> position x). Newton's 2nd law, forward positive:
%   m*x'' = F - d*x'      ->   m*x'' + d*x' = F
%   m  = mass [kg], d = linear drag coefficient [N*s/m]
%   F  = thrust [N], x = position [m], x' = velocity [m/s]
%   Drag opposes motion and is assumed linear in speed.
%
% YAW (rudder delta -> heading psi). Rotational Newton's 2nd law:
%   Iz*r' = N_delta*delta - N_r*r,   with r = psi' (turn rate [rad/s])
%   Divide by N_r:  T*r' + r = K*delta   (first-order Nomoto model)
%   T = Iz/N_r [s] (time constant), K = N_delta/N_r [1/s] (gain)
%   delta = rudder angle [rad], psi = heading [rad]
%   Damping moment N_r*r always opposes the turn rate.

%% 2. Transfer functions
% TODO: Laplace-transform each ODE (zero initial conditions) and type the
% results using s, p.m, p.d, p.K_yaw, p.T_yaw.
G_x   = 1/(p.m*s^2 + p.d*s); % X(s)/F(s) [m/N]
G_v   = 1/(p.m*s + p.d); % V(s)/F(s) [(m/s)/N]
G_psi = p.K_yaw/(s*(p.T_yaw*s + 1));

disp('X/F ='); G_x
disp('V/F ='); G_v
disp('Theta/psi ='); G_psi

%% 3. Poles and zeros
% TODO: pole(), zero() and pzmap() for each. Explain the pole at s = 0
% and what the other pole's location means physically.

% Poles are the roots of the denominator; zeros are the roots of the numerator.
% Both plants: pole at s = 0 (integrator: position/heading keep growing)
% plus one real stable pole that sets how fast velocity/turn rate settle.
fprintf('Surge poles: %s   zeros: %s\n', mat2str(pole(G_x)', 4), mat2str(zero(G_x)'));
fprintf('Velocity poles: %s   zeros: %s\n', mat2str(pole(G_v)', 4), mat2str(zero(G_v)'));   % <-- add this
fprintf('Yaw poles:   %s   zeros: %s\n', mat2str(pole(G_psi)', 4), mat2str(zero(G_psi)'));
fprintf('Hand check: -d/m = %.4f 1/s, -1/T = %.4f 1/s\n', -p.d/p.m, -1/p.T_yaw);
fprintf('Time constants: surge m/d = %.1f s, yaw T = %.1f s\n', p.m/p.d, p.T_yaw);

figure;
pzmap(G_x, G_psi);
legend('Surge X/F', 'Yaw \Theta/\Psi', 'Location', 'northwest');
title('Pole-zero map of the open-loop plants');
save_fig(gcf, figdir, '01_pole_zero_map');

%% 4. Open-loop step response
% TODO: step() of the velocity TF for a realistic thrust (try p.F_max).
% Mark the final speed and the time constant on the plot, and compare
% them with what you get by hand from the TF.

% Position has an integrator (grows forever), so plot velocity instead.
% Hand solution: v(t) = (F0/d)(1 - exp(-t/tau)),  v_ss = F0/d,  tau = m/d
F0   = p.F_max; % full thrust [N]
v_ss = F0/p.d; % predicted top speed [m/s]
tau  = p.m/p.d; % predicted time constant [s]

t = (0:0.1:80)';
v = step(F0*G_v, t); % step of size F0 = multiply TF by F0
v = v(:);

v_at_tau = interp1(t, v, tau);   % should be 63.2% of v_ss
fprintf('Top speed: hand %.2f m/s, simulated %.2f m/s\n', v_ss, v(end));
fprintf('At t = tau = %.1f s: v = %.2f m/s (%.1f%% of top speed)\n', ...
        tau, v_at_tau, 100*v_at_tau/v_ss);

figure; hold on; grid on;
plot(t, v, 'LineWidth', 2);
plot([t(1) t(end)], [v_ss v_ss], 'k--');                 % top speed
plot([tau tau], [0 v_at_tau], 'r:', 'LineWidth', 1.5);   % time constant
plot(tau, v_at_tau, 'ro', 'MarkerFaceColor', 'r');
xlabel('Time [s]'); ylabel('Velocity [m/s]');
title(sprintf('Open-loop velocity step, F = F_{max} = %.0f N', F0));
legend('v(t)', sprintf('top speed F_{max}/d = %.1f m/s', v_ss), ...
       sprintf('\\tau = m/d = %.1f s (63%%)', tau), 'Location', 'southeast');
save_fig(gcf, figdir, '02_velocity_step');

%% 5. Bode plots
% TODO: bode() of each plant over a sensible frequency range. Mark the
% corner frequency and say what the slopes mean.

% Substitute s = j*w. Each plant: integrator (pole at 0) + one real pole.
% Below the corner: -20 dB/dec, phase -90 deg (drag / damping dominates)
% Above the corner: -40 dB/dec, phase -180 deg (mass / inertia dominates)
% At the corner: phase = -135 deg.
w = logspace(-3, 2, 500);                       % 0.001 to 100 rad/s
plants  = {G_x, G_psi};
names   = {'Surge X/F', 'Yaw \Theta/\Psi'};
units   = {'[dB re 1 m/N]', '[dB re 1 rad/rad]'};
corners = [p.d/p.m, 1/p.T_yaw];                 % corner frequencies [rad/s]

% One 2x2 figure: surge on the left, yaw on the right; magnitude on top,
% phase on the bottom.
figure('Position', [100 100 1100 620]);
for k = 1:2
  [mag, ph] = bode(plants{k}, w);
  magdB = 20*log10(squeeze(mag));  ph = squeeze(ph);
  wc = corners(k);
  [magc, phc] = bode(plants{k}, wc);
  fprintf('%s: corner %.4f rad/s, |G| = %.1f dB, phase = %.0f deg\n', ...
          names{k}, wc, 20*log10(magc), phc);

  subplot(2,2,k); semilogx(w, magdB, 'LineWidth', 2); hold on; grid on;
  yl = ylim; plot([wc wc], yl, 'r--');
  ylabel(['Magnitude ' units{k}]);
  title(sprintf('%s (corner \\omega_c = %.3f rad/s)', names{k}, wc));
  legend('|G(j\omega)|', '\omega_c', 'Location', 'southwest');

  subplot(2,2,k+2); semilogx(w, ph, 'LineWidth', 2); hold on; grid on;
  plot([wc wc], [-180 -90], 'r--'); plot(wc, phc, 'ro', 'MarkerFaceColor', 'r');
  ylim([-190 -80]); ylabel('Phase [deg]'); xlabel('Frequency \omega [rad/s]');
  legend('\angle G(j\omega)', '\omega_c', '-135^\circ at corner', 'Location', 'southwest');
end
save_fig(gcf, figdir, '03_bode_surge_yaw');


%% 6. Parameter estimation write-up
