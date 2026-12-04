%% Chris: state-space model, Bode analysis, and P vs PD position control
% Oh B-Rudder (MAE 3260 final group work). Model of the GARC USV's forward
% (surge) position:
%
%       m*x'' = -d*x' + F + F_dist
%
% Run section by section (Ctrl+Enter in MATLAB) and read the comments: each
% section says WHAT it does and WHY that step is in the design.
% Figures are saved to ./figures.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('USVsim:missingShared', ['Cannot find the shared folder at\n  %s\n' ...
        'This script needs the whole repo, not just this file. On GitHub choose ' ...
        'Code > Download ZIP, unzip it, and run from inside its folders.'], shared_dir);
end
addpath(shared_dir);
if exist('OCTAVE_VERSION', 'builtin'), pkg load control; end
figdir = fullfile(here, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

p = params();
m = p.m;  d = p.d;
fprintf('m = %.0f kg, d = %.1f N*s/m, F_max = %.0f N\n', m, d, p.F_max);

%% 1. Build the state-space model by hand  x' = A x + B u,  y = C x + D u
% (Course workflow, Group Work 7W/7F: write A, B, C, D by hand first, then
% hand them to MATLAB's ss / tf / bode.)
% WHY: state space turns one 2nd-order ODE into two 1st-order ODEs. That is
% the form simulators (ode45, lsim) integrate, and it scales to multi-input,
% multi-output models later (e.g. adding heading).
%
% Step 1a. Choose states that are physical and measurable:
%   x1 = position x   [m]
%   x2 = velocity x'  [m/s]
% Step 1b. Input: u = F = propeller THRUST [N] (forward push from the
% engine; the rudder only steers and does not appear in this model).
% Step 1c. Write each state's derivative from the ODE m*x'' = -d*x' + F:
%   x1' = x2                         (definition of velocity)
%   x2' = -(d/m) x2 + (1/m) F        (Newton's 2nd law divided by m)
% Step 1d. Read off the matrices (rows = equations, columns = states):
%   A = [0  1 ;  0  -d/m]     B = [0 ; 1/m]
% Step 1e. Output: we measure BOTH states, y = [x ; x'], so
%   C = eye(2) = [1 0 ; 0 1]  D = [0 ; 0]
A = [0  1;
     0 -d/m];
B = [0;
     1/m];
C = eye(2);
D = [0; 0];
sys = ss(A, B, C, D);        % 1 input (thrust), 2 outputs (position, velocity)

% For control design we look at one output at a time. Row 1 of C picks
% position, so the position "plant" is output 1 of sys:
G  = ss(A, B, C(1,:), 0);    % thrust F -> position x  (the "plant")
% The disturbance (wind/current) is also a force, so it enters exactly
% like thrust: same input column B.
Bd = [0; 1/m];
Gd = ss(A, Bd, C(1,:), 0);   % disturbance F_dist -> position x

%% 2. Check against Laya's transfer function, and the eigenvalues of A
% WHY: two people derived the same physics two ways (Laplace vs state
% space). If they don't match, one of you has an error.
%
% Laplace of m*x'' + d*x' = F  ->  X(s)/F(s) = 1 / (m s^2 + d s)
s = tf('s');
G_laya = 1/(m*s^2 + d*s);
% tf(sys) has one transfer function per output (2 rows, 1 column):
%   row 1 = X(s)/F(s)  (position)     row 2 = V(s)/F(s) = 1/(m s + d)
G_all     = tf(sys);
G_from_ss = G_all(1,1);      % pick row 1 (position) to compare with Laya

disp('Transfer function from state space, row 1 (position):'); G_from_ss
disp('Row 2 (velocity):');                                     G_all(2,1)
disp('Laya''s transfer function:');                            G_laya

% Eigenvalues of A = open-loop poles. They must equal the poles of Laya's TF.
lambda_ol = eig(A);
fprintf('eig(A)        = %s\n', mat2str(lambda_ol', 4));
fprintf('poles(G_laya) = %s\n', mat2str(pole(G_laya)', 4));
% Expect 0 (integrator: thrust -> velocity -> position) and -d/m = -1/tau.
% tau = m/d is the velocity time constant (about 12 s).
diff_check = norm(freqresp(G_from_ss - G_laya, 1));  % should be ~0
fprintf('|G_ss - G_laya| at 1 rad/s = %.2e  (should be ~0)\n\n', diff_check);

%% 3. Open-loop Bode plot of the plant
% WHY: the Bode plot shows how the boat responds to thrust that oscillates
% at each frequency. Read three things off it:
%   - Low frequency: slope -20 dB/dec from the integrator (pole at 0).
%   - Corner at w = d/m (about 0.08 rad/s): drag stops mattering above it.
%   - High frequency: slope -40 dB/dec, phase -> -180 deg (pure mass).
% Phase approaching -180 deg is why P-only control will be poorly damped.
w = logspace(-3, 1, 400);
figure('Name', 'Open-loop plant');
bode(G, w); grid on;
title('Open-loop plant X(s)/F(s) (thrust to position)');
print(fullfile(figdir, '01_plant_bode.png'), '-dpng', '-r150');

%% 4. P control: loop gain, margins, step response
% Controller: F = Kp*(r - x). Loop gain L(s) = Kp*G(s).
% WHY margins: gain margin (GM) = how much more gain before instability;
% phase margin (PM) = how much extra lag before instability. PM also
% predicts damping: roughly zeta = PM/100 for PM below 60 deg.
Kp = 500;                         % [N/m] 500 N of thrust per metre of error
L_P = Kp*G;
[GM_P, PM_P, ~, wc_P] = margin(L_P);
fprintf('P:  Kp = %g N/m  ->  PM = %.1f deg at %.3f rad/s\n', Kp, PM_P, wc_P);
% Closed loop: zeta = d / (2*sqrt(Kp*m)). It is small, so expect big overshoot.
zeta_P = d/(2*sqrt(Kp*m));
fprintf('    predicted zeta = %.3f\n', zeta_P);
% (The P loop gain is plotted together with PD at the end of section 5.)

%% 5. PD control: add derivative action to buy damping
% Controller: F = Kp*e + Kd*e'. C(s) = Kp + Kd*s.
% WHY: derivative action reacts to velocity, like adding extra drag that
% only exists in the controller. The closed loop becomes
%   m s^2 + (d + Kd) s + Kp = 0  ->  zeta = (d + Kd) / (2*sqrt(Kp*m))
% so we can pick Kd for a target damping ratio. In the Bode plot, the zero
% at s = -Kp/Kd adds up to +90 deg of phase near crossover, which is what
% raises the phase margin.
zeta_target = 0.7;
Kd = 2*zeta_target*sqrt(Kp*m) - d;   % [N*s/m]
fprintf('PD: Kp = %g N/m, Kd = %.0f N*s/m  (zeta target %.1f)\n', Kp, Kd, zeta_target);
% Ideal (unfiltered) PD: C = Kp + Kd*s. The group quotes these unfiltered
% numbers so they match the zeta = 0.7 design, the A - B*K poles in 5b, and
% Isaac's table. (A real derivative would need a noise filter,
% Kd*s/(Tf*s + 1); with Tf = (Kd/Kp)/10 it changes OS to about 2.5% and
% PM to about 60 deg.)
C_PD = Kp + Kd*s;
L_PD = C_PD*G;
[GM_PD, PM_PD, ~, wc_PD] = margin(L_PD);
fprintf('    PM = %.1f deg at %.3f rad/s\n\n', PM_PD, wc_PD);

% One Bode plot with both loop gains. Same Kp, so the only difference is the
% PD zero at s = -Kp/Kd: it barely moves the magnitude but lifts the phase
% near crossover, which is where the phase margin is read.
[magP,  phP]  = bode(L_P,  w);
[magPD, phPD] = bode(L_PD, w);
magP  = 20*log10(squeeze(magP));   phP  = squeeze(phP);
magPD = 20*log10(squeeze(magPD));  phPD = squeeze(phPD);
% Pin both phase curves to -90 deg at low frequency (bode may add +/-360).
phP  = phP  - 360*round((phP(1)  + 90)/360);
phPD = phPD - 360*round((phPD(1) + 90)/360);
cP = [0 0.447 0.741];  cPD = [0.850 0.325 0.098];

figure('Name', 'Loop gain, P vs PD', 'Position', [100 100 760 600]);
subplot(2,1,1);
hP  = semilogx(w, magP,  'Color', cP,  'LineWidth', 1.5); hold on; grid on;
hPD = semilogx(w, magPD, 'Color', cPD, 'LineWidth', 1.5);
plot(w([1 end]), [0 0], 'k:');
plot(wc_P,  0, 'o', 'Color', cP,  'MarkerFaceColor', cP);
plot(wc_PD, 0, 'o', 'Color', cPD, 'MarkerFaceColor', cPD);
ylabel('Magnitude [dB]');
title(sprintf('Loop gain L = C G, Kp = %g (PD: Kd = %.0f)', Kp, Kd));
legend([hP hPD], sprintf('P   (\\omega_c = %.3f rad/s)', wc_P), ...
       sprintf('PD  (\\omega_c = %.3f rad/s)', wc_PD), 'Location', 'southwest');

subplot(2,1,2);
semilogx(w, phP,  'Color', cP,  'LineWidth', 1.5); hold on; grid on;
semilogx(w, phPD, 'Color', cPD, 'LineWidth', 1.5);
plot(w([1 end]), [-180 -180], 'k:');
% Phase margin = gap from -180 deg up to the phase at gain crossover.
plot([wc_P  wc_P],  [-180 -180 + PM_P],  'Color', cP,  'LineWidth', 3);
plot([wc_PD wc_PD], [-180 -180 + PM_PD], 'Color', cPD, 'LineWidth', 3);
text(wc_P*0.9,   -150, sprintf('PM_P = %.1f^\\circ', PM_P), ...
     'Color', cP, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
text(wc_PD*1.15, -180 + PM_PD/2,    sprintf('PM_{PD} = %.1f^\\circ', PM_PD), ...
     'Color', cPD, 'FontWeight', 'bold');
ylim([-200 -60]);
ylabel('Phase [deg]'); xlabel('Frequency \omega [rad/s]');
print(fullfile(figdir, '02_loopgain_P_vs_PD_margins.png'), '-dpng', '-r150');

%% 5b. Closed loop in state space: A_cl = A - B*K
% WHY: the same P and PD designs, written as state feedback, so the poles
% come straight from eig() of a 2x2 matrix (the Group Work 7F workflow).
%
% Step 1. Write the controller as feedback on the states:
%   F = Kp*(r - x) - Kd*x'  =  -[Kp Kd]*[x; x'] + Kp*r  =  -K*x_state + Kp*r
%   so K = [Kp Kd]   (P control is just Kd = 0).
% Step 2. Substitute into x' = A x + B F:
%   x' = (A - B*K) x + B*Kp*r   ->   A_cl = A - B*K
%      = [   0        1     ;
%          -Kp/m   -(d+Kd)/m ]
% Step 3. Compare with the standard 2nd-order form s^2 + 2*zeta*wn*s + wn^2:
%   wn   = sqrt(Kp/m)                  (Kd does not change wn)
%   zeta = (d + Kd) / (2*sqrt(Kp*m))
% Step 4. Check numerically: for a complex pole pair lambda,
%   wn = |lambda|   and   zeta = -real(lambda)/|lambda|.
% This F = Kp*(r - x) - Kd*x' is exactly the "derivative on the measurement"
% law used in section 6, so its step response has these same poles.
K_P  = [Kp 0];
K_PD = [Kp Kd];
A_cl_P  = A - B*K_P;
A_cl_PD = A - B*K_PD;

lam_P  = eig(A_cl_P);
lam_PD = eig(A_cl_PD);
wn_P   = abs(lam_P(1));    zeta_P_ss  = -real(lam_P(1))/abs(lam_P(1));
wn_PD  = abs(lam_PD(1));   zeta_PD_ss = -real(lam_PD(1))/abs(lam_PD(1));

disp('A_cl (P):');  disp(A_cl_P)
disp('A_cl (PD):'); disp(A_cl_PD)
fprintf('%-4s %22s %12s %10s %14s\n', '', 'eig(A_cl)', 'wn [rad/s]', 'zeta', 'zeta (hand)');
fprintf('%-4s %22s %12.3f %10.3f %14.3f\n', 'P',  num2str(lam_P(1), 4),  wn_P,  zeta_P_ss,  d/(2*sqrt(Kp*m)));
fprintf('%-4s %22s %12.3f %10.3f %14.3f\n\n', 'PD', num2str(lam_PD(1), 4), wn_PD, zeta_PD_ss, (d+Kd)/(2*sqrt(Kp*m)));
% Expect wn ~ 0.48 rad/s for both, zeta ~ 0.08 (P) and ~ 0.70 (PD).

%% 6. Side-by-side step responses (5 m position command)
% WHY: this is the headline plot of the section. Same Kp, so any change
% comes only from derivative action.
%
% Design choice: put the derivative on the MEASUREMENT, not the error:
%   F = Kp*(r - x) - Kd*x'
% If the derivative acted on the error, a step in r would have an infinite
% slope at t = 0 and command a huge thrust spike ("derivative kick"). On
% the measurement, the closed-loop poles are identical (same damping), but
% there is no extra zero, so overshoot is lower and the thrust stays sane.
% The loop gain, and so the margins in sections 4-5, are unchanged.
r = 5;                                % [m] reference step (sized so Kp*r < F_max)
T_P  = feedback(L_P, 1);              % r -> x, P
T_PD = minreal(Kp*feedback(G, C_PD)); % r -> x, PD with derivative on measurement
t = linspace(0, 120, 6000)';
y_P  = r*step(T_P,  t);
y_PD = r*step(T_PD, t);
mP  = step_metrics(t, y_P,  r);
mPD = step_metrics(t, y_PD, r);

figure('Name', 'P vs PD step', 'Position', [100 100 900 380]);
subplot(1,2,1);
plot(t, y_P, 'LineWidth', 1.5); hold on; ref_line(r);
title(sprintf('P: Kp = %g  (OS %.1f%%, Ts %.1f s)', Kp, mP.overshoot_pct, mP.settling_time));
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
subplot(1,2,2);
plot(t, y_PD, 'LineWidth', 1.5); hold on; ref_line(r);
title(sprintf('PD: Kp = %g, Kd = %.0f  (OS %.1f%%, Ts %.1f s)', Kp, Kd, mPD.overshoot_pct, mPD.settling_time));
xlabel('Time [s]'); ylabel('Position x [m]'); grid on;
print(fullfile(figdir, '04_step_P_vs_PD.png'), '-dpng', '-r150');

fprintf('%-4s %10s %10s %12s\n', '', 'OS [%]', 'Tr [s]', 'Ts(2%) [s]');
fprintf('%-4s %10.1f %10.2f %12.1f\n', 'P',  mP.overshoot_pct,  mP.rise_time,  mP.settling_time);
fprintf('%-4s %10.1f %10.2f %12.1f\n\n', 'PD', mPD.overshoot_pct, mPD.rise_time, mPD.settling_time);

%% 7. Reality check: does the controller ask for more thrust than exists?
% WHY: linear analysis assumes any force is available. The engine tops out
% at F_max (~3.6 kN). If the commanded force exceeds that, the real boat is
% slower than the plot. Say so in the report; it shows engineering judgment.
U_P  = feedback(Kp, G);              % r -> F, P:  Kp / (1 + Kp G)
U_PD = minreal(Kp - C_PD*T_PD);      % r -> F, PD: F = Kp r - C_PD x
u_P  = r*step(U_P,  t);
u_PD = r*step(U_PD, t);
fprintf('Peak thrust: P = %.0f N, PD = %.0f N, limit F_max = %.0f N\n', ...
        max(abs(u_P)), max(abs(u_PD)), p.F_max);

%% 8. Disturbance rejection: 200 N step of wind/current
% x/F_dist = G / (1 + C G). Final value with P: F_dist/Kp (an offset that
% never goes away). PD has the same offset, since derivative action does
% nothing at steady state. Isaac's integral term is what removes it.
S_P  = feedback(G, Kp);
% PD: written from section 5b's closed loop, x' = A_cl x + Bd F_dist. Same
% result as feedback(G, C_PD), but it also runs in Octave, which cannot
% convert the improper C_PD = Kp + Kd*s to state space.
S_PD = ss(A_cl_PD, Bd, C(1,:), 0);
xd_P  = p.F_dist*step(S_P,  t);
xd_PD = p.F_dist*step(S_PD, t);
figure('Name', 'Disturbance');
plot(t, xd_P, t, xd_PD, 'LineWidth', 1.5); grid on;
legend('P', 'PD', 'Location', 'southeast');
xlabel('Time [s]'); ylabel('Position error [m]');
title(sprintf('Response to %g N disturbance step (offset = F_{dist}/K_p = %.2f m)', p.F_dist, p.F_dist/Kp));
print(fullfile(figdir, '05_disturbance_P_vs_PD.png'), '-dpng', '-r150');

