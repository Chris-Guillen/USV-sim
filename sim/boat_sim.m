function boat_sim()
%BOAT_SIM  Interactive control simulator for the GARC USV.
%   Run:  boat_sim
%   The menu at the top right picks the mode:
%     Surge   - forward/back position control with the engine (below).
%     Lateral - left/right perturbations about a straight track, held by
%               the rudder (see LATERAL MODE further down).
%   Move the sliders and every plot re-simulates immediately. Press "Play"
%   to animate the boat from above (press again to stop; moving a slider
%   also stops it and resets the view to t = 0), or "Save GIF" to export the animation
%   (for the portfolio page).
%
%   HOW IT WORKS (the design, in order):
%   1. Physics: the same model as chris_position_ss.m,
%          m*v' = -d*v + F + F_dist,   x' = v
%      integrated numerically (4th-order Runge-Kutta, fixed 0.02 s step).
%   2. Actuator: the engine can only push so hard, so the commanded thrust
%      is clipped to +/- F_max. This is the one thing the transfer-function
%      analysis cannot capture, and it is why we simulate at all.
%   3. Controller: PID with the derivative on the measured velocity
%      (no "derivative kick" on a step command):
%          F = Kp*(r - x) + Ki*integral(r - x) - Kd*v
%      Anti-windup: the integral stops growing while the thrust is
%      saturated, or it would build up a huge overshoot.
%   4. Scenario: step command to r metres at t = 0, then a wind/current
%      disturbance F_dist switches on at t = 30 s.
%   5. The dashed line is the same simulation WITHOUT the thrust limit,
%      i.e. what the linear analysis predicts. Where the two lines differ,
%      saturation is changing the answer.
%
%   LATERAL MODE (same model as chris/chris_lateral_ss.m):
%   1. Physics, boat driving along the x axis at speed U, y = metres to
%      the right of the track, psi = heading error (+ = bow right):
%          y'   = U*sin(psi) + v_c          (exact kinematics)
%          psi' = r
%          T*r' + r = K*delta + T*M_d/Iz    (first-order Nomoto yaw)
%   2. Actuator: a rudder servo that can only turn so far (+/- limit) and
%      so fast (deg/s rate limit). Both are in the simulated boat.
%   3. Controller: full state feedback on GPS, compass and gyro,
%          delta = -(k_y*y + k_psi*psi + k_r*r)
%      The default gains place the closed-loop poles at wn = 0.5 rad/s,
%      zeta = 0.8 and -1.2 rad/s (derived in chris_lateral_ss.m).
%   4. Scenario: a wave kicks the heading at t = 0, then a side current
%      and/or a gust yaw moment switch on at t = 30 s. Negative values
%      mean "to the left".
%   5. Dashed = linear theory (sin(psi) ~ psi, no rudder limits);
%      dotted = rudder held centred (no control).
%
%   Works in MATLAB (R2014b+) and GNU Octave. Uses classic uicontrol
%   sliders rather than App Designer so the whole design is readable here.

here = fileparts(mfilename('fullpath'));
shared_dir = fullfile(here, '..', 'shared');
if ~exist(fullfile(shared_dir, 'params.m'), 'file')
  error('USVsim:missingShared', ['Cannot find the shared folder at\n  %s\n' ...
        'This script needs the whole repo, not just this file. On GitHub choose ' ...
        'Code > Download ZIP, unzip it, and run from inside its folders.'], shared_dir);
end
addpath(shared_dir);
p = params();

% ---- Slider definitions: {field, label, min, max, start value, format}
% Surge (forward/back) mode
S.surge = {
  'Kp',   'Kp  [N/m]',        0,    3000, 500,      '%.0f'
  'Kd',   'Kd  [N s/m]',      0,    5000, 1285,     '%.0f'
  'Ki',   'Ki  [N/(m s)]',    0,    200,  0,        '%.0f'
  'm',    'Mass m [kg]',      1000, 4000, p.m,      '%.0f'
  'd',    'Drag d [N s/m]',   50,   400,  p.d,      '%.0f'
  'Fd',   'Disturbance [N]', -800,  800,  p.F_dist, '%.0f'
  'r',    'Command r [m]',    1,    40,   5,        '%.1f'
  'Fmax', 'Thrust limit [N]', 500,  8000, p.F_max,  '%.0f'
};
% Lateral (left/right) mode. Default gains from pole placement, so they
% follow params.m if the group changes K, T or the cruise speed.
G = lateral_default_gains(p);
S.lat = {
  'ky',    'k_y [deg rudder / m]',   0,   6,    G.ky_deg, '%.2f'
  'kpsi',  'k_psi [-]',              0,   4,    G.kpsi,   '%.2f'
  'kr',    'k_r [s]',                0,   4,    G.kr,     '%.2f'
  'psi0',  'Heading kick at t=0 [deg]', -30, 30, 5,      '%.0f'
  'vc',    'Side current [m/s]',    -1,   1,    0.2,      '%.2f'
  'Md',    'Gust yaw moment [N m]', -1000, 1000, 0,      '%.0f'
  'U',     'Speed U [m/s]',          2,   20,   p.v_cru,  '%.1f'
  'dmax',  'Rudder limit [deg]',     5,   45,   rad2deg(p.delta_max), '%.0f'
  'drate', 'Rudder rate limit [deg/s]', 2, 60,  10,       '%.0f'
};
modes = {'surge', 'lat'};

fig = figure('Name', 'Oh B-Rudder: GARC control simulator', ...
             'NumberTitle', 'off', 'Color', 'w', 'Position', [60 60 1200 720]);

% ---- Axes: position, thrust, top-down view
ax.x   = axes('Parent', fig, 'Position', [0.07 0.58 0.55 0.36]);
ax.F   = axes('Parent', fig, 'Position', [0.07 0.10 0.55 0.36]);
ax.top = axes('Parent', fig, 'Position', [0.68 0.62 0.29 0.32]);

% ---- Mode menu, then one set of sliders per mode (only one set visible)
h.mode = uicontrol(fig, 'Style', 'popupmenu', 'Units', 'normalized', ...
          'Position', [0.68 0.545 0.29 0.04], ...
          'String', {'Surge: forward/back position (engine)', ...
                     'Lateral: left/right perturbations (rudder)'}, ...
          'Value', 1, 'Callback', @(~,~) mode_changed(fig));
h.sl = struct(); h.txt = struct(); h.group = struct();
for mi = 1:numel(modes)
  md = modes{mi};  Sm = S.(md);  h.group.(md) = [];
  for k = 1:size(Sm, 1)
    y = 0.495 - (k-1)*0.047;
    h1 = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
              'Position', [0.68 y+0.02 0.19 0.024], 'String', Sm{k,2}, ...
              'HorizontalAlignment', 'left', 'BackgroundColor', 'w');
    h.txt.(md).(Sm{k,1}) = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
              'Position', [0.88 y+0.02 0.09 0.024], 'String', sprintf(Sm{k,6}, Sm{k,5}), ...
              'HorizontalAlignment', 'right', 'BackgroundColor', 'w');
    h.sl.(md).(Sm{k,1}) = uicontrol(fig, 'Style', 'slider', 'Units', 'normalized', ...
              'Position', [0.68 y 0.29 0.02], 'Min', Sm{k,3}, 'Max', Sm{k,4}, ...
              'Value', Sm{k,5}, 'Callback', @(~,~) update(fig));
    h.group.(md) = [h.group.(md), h1, h.txt.(md).(Sm{k,1}), h.sl.(md).(Sm{k,1})];
  end
end
set(h.group.lat, 'Visible', 'off');
h.play = uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'String', 'Play', ...
          'Position', [0.68 0.04 0.09 0.045], 'Callback', @(~,~) play_pressed(fig));
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'String', 'Save GIF', ...
          'Position', [0.78 0.04 0.09 0.045], ...
          'Callback', @(~,~) animate(fig, fullfile(here, 'boat_sim.gif')));
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'String', 'Reset', ...
          'Position', [0.88 0.04 0.09 0.045], 'Callback', @(~,~) reset_sliders(fig));

data.S = S; data.h = h; data.ax = ax; data.p = p; data.mode = 'surge';
data.play_id = 0;   % bumped to cancel a running animation (see animate)
set(fig, 'UserData', data);
update(fig);
end

% =========================================================================
function v = read_sliders(fig)
% Read the current mode's sliders into a struct and refresh their labels.
data = get(fig, 'UserData');  md = data.mode;  Sm = data.S.(md);
for k = 1:size(Sm, 1)
  f = Sm{k,1};
  v.(f) = get(data.h.sl.(md).(f), 'Value');
  set(data.h.txt.(md).(f), 'String', sprintf(Sm{k,6}, v.(f)));
end
end

function reset_sliders(fig)
data = get(fig, 'UserData');  md = data.mode;  Sm = data.S.(md);
for k = 1:size(Sm, 1)
  set(data.h.sl.(md).(Sm{k,1}), 'Value', Sm{k,5});
end
update(fig);
end

function mode_changed(fig)
% Swap which slider set is visible, then re-simulate in the new mode.
data = get(fig, 'UserData');
if get(data.h.mode, 'Value') == 1, data.mode = 'surge'; else, data.mode = 'lat'; end
set(data.h.group.surge, 'Visible', onoff(strcmp(data.mode, 'surge')));
set(data.h.group.lat,   'Visible', onoff(strcmp(data.mode, 'lat')));
set(fig, 'UserData', data);
update(fig);
end

function str = onoff(tf)
if tf, str = 'on'; else, str = 'off'; end
end

% =========================================================================
function out = simulate(v, use_limit)
%SIMULATE  Closed-loop surge (forward/back) simulation. use_limit = false skips saturation.
dt = 0.02;  t = (0:dt:90)';  N = numel(t);
t_dist = 30;                         % disturbance switches on here [s]
X = zeros(N, 2);                     % states [x, v]
F = zeros(N, 1);  z = 0;             % thrust, integral of error

for k = 1:N-1
  e = v.r - X(k,1);
  F_cmd = v.Kp*e + v.Ki*z - v.Kd*X(k,2);          % PID, D on measurement
  if use_limit
    F(k) = min(max(F_cmd, -v.Fmax), v.Fmax);       % actuator saturation
  else
    F(k) = F_cmd;
  end
  if ~use_limit || F(k) == F_cmd, z = z + e*dt; end % anti-windup (clamping)

  Fd = v.Fd*(t(k) >= t_dist);
  f = @(s) [s(2); (-v.d*s(2) + F(k) + Fd)/v.m];    % the boat's ODE
  s = X(k,:)';                                     % RK4 step
  k1 = f(s); k2 = f(s + dt/2*k1); k3 = f(s + dt/2*k2); k4 = f(s + dt*k3);
  X(k+1,:) = (s + dt/6*(k1 + 2*k2 + 2*k3 + k4))';
end
F(N) = F(N-1);
out.t = t; out.x = X(:,1); out.v = X(:,2); out.F = F; out.t_dist = t_dist;
out.frame_step = 10;                 % animate every 0.2 s
end

% =========================================================================
function update(fig)
stop_playback(fig);            % new physics: cancel any animation and restart at t = 0
data = get(fig, 'UserData');
if strcmp(data.mode, 'lat'), update_lateral(fig); return; end
v = read_sliders(fig);
sim = simulate(v, true);       % real boat (thrust limited)
lin = simulate(v, false);      % linear-theory prediction
ax = data.ax;

% Position vs time
cla(ax.x); hold(ax.x, 'on'); ylim(ax.x, 'auto'); ylim(ax.F, 'auto');
plot(ax.x, lin.t, lin.x, '--', 'Color', [0.6 0.6 0.6]);
plot(ax.x, sim.t, sim.x, 'LineWidth', 2, 'Color', [0 0.35 0.7]);
plot(ax.x, [0 sim.t(end)], [v.r v.r], 'k:');
yl = get(ax.x, 'YLim');
plot(ax.x, [sim.t_dist sim.t_dist], yl, 'Color', [0.85 0.4 0.1]);
text(sim.t_dist + 1, yl(1) + 0.1*diff(yl), 'disturbance on', 'Parent', ax.x, ...
     'Color', [0.85 0.4 0.1]);
m = step_metrics(sim.t(sim.t < sim.t_dist), sim.x(sim.t < sim.t_dist), v.r);
title(ax.x, sprintf('Position   (overshoot %.0f%%, 2%% settling %.1f s, final error %.2f m)', ...
      m.overshoot_pct, m.settling_time, v.r - sim.x(end)));
ylabel(ax.x, 'x [m]'); grid(ax.x, 'on');
legend(ax.x, {'linear theory (no thrust limit)', 'simulated boat', 'command'}, ...
       'Location', 'southeast');

% Thrust vs time
cla(ax.F); hold(ax.F, 'on');
plot(ax.F, lin.t, lin.F/1e3, '--', 'Color', [0.6 0.6 0.6]);
plot(ax.F, sim.t, sim.F/1e3, 'LineWidth', 2, 'Color', [0 0.35 0.7]);
plot(ax.F, [0 sim.t(end)],  [v.Fmax v.Fmax]/1e3, 'r--');
plot(ax.F, [0 sim.t(end)], -[v.Fmax v.Fmax]/1e3, 'r--');
title(ax.F, 'Thrust command (red dashed = engine limit)');
legend(ax.F, 'off');
xlabel(ax.F, 'Time [s]'); ylabel(ax.F, 'F [kN]'); grid(ax.F, 'on');

data.sim = sim; data.v = v;
set(fig, 'UserData', data);
draw_top(fig, 1);
end

% =========================================================================
function draw_top(fig, k)
% Top-down view of the boat at time index k.
data = get(fig, 'UserData');
if strcmp(data.mode, 'lat'), draw_top_lateral(fig, k); return; end
sim = data.sim; v = data.v; a = data.ax.top;
L = data.p.L;  B = data.p.B;
hull = [-L/2 -B/2; L/3 -B/2; L/2 0; L/3 B/2; -L/2 B/2];   % pointed bow
xmin = min([0; sim.x]) - L;  xmax = max([v.r; sim.x]) + L;

cla(a); hold(a, 'on');
fill([xmin xmax xmax xmin], [-6 -6 6 6], [0.85 0.93 1], 'EdgeColor', 'none', 'Parent', a);
plot(a, v.r, 0, 'o', 'MarkerSize', 12, 'MarkerFaceColor', [1 0.55 0], 'MarkerEdgeColor', 'k');
fill(hull(:,1) + sim.x(k), hull(:,2), [0.25 0.25 0.3], 'Parent', a);
if sim.t(k) >= sim.t_dist && v.Fd ~= 0         % disturbance arrow
  dir = sign(v.Fd);
  quiver(a, sim.x(k) - dir*L, 4, dir*L*0.8, 0, 0, 'Color', [0.85 0.4 0.1], ...
         'LineWidth', 2, 'MaxHeadSize', 2);
end
set(a, 'YDir', 'normal');
axis(a, [xmin xmax -6 6]); axis(a, 'equal'); set(a, 'YTick', []);
xlim(a, [xmin xmax]);
title(a, sprintf('Top view   t = %4.1f s   x = %5.2f m', sim.t(k), sim.x(k)));
xlabel(a, 'x [m]   (orange buoy = target)'); ylabel(a, '');
end

% =========================================================================
function play_pressed(fig)
% The Play button doubles as Stop while an animation is running.
data = get(fig, 'UserData');
if strcmp(get(data.h.play, 'String'), 'Stop')
  stop_playback(fig);
else
  animate(fig, '');
end
end

function stop_playback(fig)
% Cancel a running animation. MATLAB runs slider and button callbacks
% in the middle of the animation loop (at drawnow/pause), so the loop
% checks this counter every frame and quits when it has changed.
data = get(fig, 'UserData');
data.play_id = data.play_id + 1;
set(fig, 'UserData', data);
set(data.h.play, 'String', 'Play');
end

function animate(fig, gif_file)
% Play the stored simulation from t = 0. With gif_file set, also write
% each frame. Pressing Play again, Stop, or moving any slider cancels it.
stop_playback(fig);                  % only one animation at a time
data = get(fig, 'UserData');
my_id = data.play_id;
if isempty(gif_file), set(data.h.play, 'String', 'Stop'); end
idx = 1:data.sim.frame_step:numel(data.sim.t);   % every 0.2 s of sim time
for j = 1:numel(idx)
  if ~ishandle(fig), return; end
  data = get(fig, 'UserData');
  if data.play_id ~= my_id, return; end   % cancelled: a newer action owns the view
  draw_top(fig, idx(j));
  drawnow;
  if isempty(gif_file)
    pause(0.03);
  else
    frame = getframe(fig);
    if exist('OCTAVE_VERSION', 'builtin')
      % Octave's rgb2ind has no colour-count option; its imwrite takes RGB.
      args = {frame.cdata};
    else
      [im, map] = rgb2ind(frame.cdata, 128);   % MATLAB: GIF needs indexed colour
      args = {im, map};
    end
    if j == 1
      imwrite(args{:}, gif_file, 'gif', 'LoopCount', Inf, 'DelayTime', 0.05);
    else
      imwrite(args{:}, gif_file, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
    end
  end
end
if ~isempty(gif_file), fprintf('Saved %s\n', gif_file); end
set(data.h.play, 'String', 'Play');
end

% =========================================================================
%  LATERAL MODE
% =========================================================================
function G = lateral_default_gains(p)
% Pole placement by hand (same as chris_lateral_ss.m, section 4).
% Closed loop:  T s^3 + (1 + K k_r) s^2 + K k_psi s + K U k_y = 0
wn = 0.5;  zeta = 0.8;  p3 = -1.2;
c = real(poly([-zeta*wn + 1i*wn*sqrt(1 - zeta^2), ...
               -zeta*wn - 1i*wn*sqrt(1 - zeta^2), p3]));
K = p.K_yaw;  T = p.T_yaw;  U = p.v_cru;
G.kr     = (T*c(2) - 1)/K;
G.kpsi   =  T*c(3)/K;
G.ky_deg =  rad2deg(T*c(4)/(K*U));
end

function out = simulate_lateral(v, p, how)
%SIMULATE_LATERAL  how = 'real'   : sin(psi), rudder limit + rate limit
%                       'linear' : psi instead of sin(psi), no limits
%                       'open'   : rudder held at zero (no control)
dt = 0.01;  t = (0:dt:60)';  N = numel(t);
t_dist = 30;                                % current / gust switch on [s]
K = p.K_yaw;  T = p.T_yaw;  tau = 0.05;     % rudder servo time constant [s]
ky = deg2rad(v.ky);                         % slider is deg/m -> rad/m
dmax = deg2rad(v.dmax);  drate = deg2rad(v.drate);
X = zeros(N, 4);                            % [y, psi, r, delta_actual]
X(1,2) = deg2rad(v.psi0);
dcmd = zeros(N, 1);

for k = 1:N-1
  on = t(k) >= t_dist;
  vc = v.vc*on;  Md = v.Md*on;
  s = X(k,:)';
  switch how
    case 'open',   dc = 0;
    otherwise,     dc = -(ky*s(1) + v.kpsi*s(2) + v.kr*s(3));
  end
  if strcmp(how, 'real'), dc = min(max(dc, -dmax), dmax); end
  dcmd(k) = dc;
  f = @(s) lateral_rhs(s, dc, vc, Md, v.U, K, T, p.Iz, tau, drate, how);
  k1 = f(s); k2 = f(s + dt/2*k1); k3 = f(s + dt/2*k2); k4 = f(s + dt*k3);
  X(k+1,:) = (s + dt/6*(k1 + 2*k2 + 2*k3 + k4))';
end
dcmd(N) = dcmd(N-1);
out.t = t; out.y = X(:,1); out.psi = X(:,2); out.r = X(:,3); out.delta = X(:,4);
out.dcmd = dcmd; out.t_dist = t_dist; out.U = v.U; out.frame_step = 20;
out.x = v.U*cumsum([0; cos(X(1:end-1,2))])*dt;   % distance along the track
end

function ds = lateral_rhs(s, dc, vc, Md, U, K, T, Iz, tau, drate, how)
% s = [y; psi; r; delta]. The rudder follows its command through a fast
% servo; in the real boat the servo speed is capped at the rate limit.
if strcmp(how, 'real'), side = U*sin(s(2)); else, side = U*s(2); end
ddelta = (dc - s(4))/tau;
if strcmp(how, 'real'), ddelta = min(max(ddelta, -drate), drate); end
ds = [side + vc;
      s(3);
      (K*s(4) - s(3))/T + Md/Iz;
      ddelta];
end

function update_lateral(fig)
data = get(fig, 'UserData');
v = read_sliders(fig);  p = data.p;
sim = simulate_lateral(v, p, 'real');
lin = simulate_lateral(v, p, 'linear');
opn = simulate_lateral(v, p, 'open');
ax = data.ax;

% Cross-track error vs time
cla(ax.x); hold(ax.x, 'on');
plot(ax.x, opn.t, opn.y, ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2);
plot(ax.x, lin.t, lin.y, '--', 'Color', [0.6 0.6 0.6]);
plot(ax.x, sim.t, sim.y, 'LineWidth', 2, 'Color', [0 0.35 0.7]);
plot(ax.x, [0 sim.t(end)], [0 0], 'k:');
span = max([abs(sim.y); abs(lin.y); 0.5]);
ylim(ax.x, 1.6*[-span span]);               % no-control line runs off: that's the point
yl = get(ax.x, 'YLim');
plot(ax.x, [sim.t_dist sim.t_dist], yl, 'Color', [0.85 0.4 0.1]);
text(sim.t_dist + 1, yl(1) + 0.1*diff(yl), 'disturbance on', 'Parent', ax.x, ...
     'Color', [0.85 0.4 0.1]);
pre = sim.t < sim.t_dist;
[pk, ipk] = max(abs(sim.y(pre)));
back = find(abs(sim.y(pre)) > 0.5, 1, 'last');
if isempty(back), t_back = 0; else, t_back = sim.t(min(back + 1, sum(pre))); end
title(ax.x, sprintf(['Cross-track error  (peak %.2f m at %.1f s, back within 0.5 m by %.1f s, ' ...
      'final offset %.2f m)'], pk, sim.t(ipk), t_back, sim.y(end)));
ylabel(ax.x, 'y [m]   (+ = right of track)'); grid(ax.x, 'on');
legend(ax.x, {'no control (rudder centred)', 'linear theory (no rudder limits)', ...
       'simulated boat'}, 'Location', 'southeast');

% Rudder angle vs time
cla(ax.F); hold(ax.F, 'on');
plot(ax.F, lin.t, rad2deg(lin.delta), '--', 'Color', [0.6 0.6 0.6]);
plot(ax.F, sim.t, rad2deg(sim.dcmd), ':', 'Color', [0.3 0.6 0.9]);
plot(ax.F, sim.t, rad2deg(sim.delta), 'LineWidth', 2, 'Color', [0 0.35 0.7]);
plot(ax.F, [0 sim.t(end)],  [v.dmax v.dmax], 'r--');
plot(ax.F, [0 sim.t(end)], -[v.dmax v.dmax], 'r--');
title(ax.F, sprintf('Rudder angle (red dashed = +/-%.0f deg limit, servo capped at %.0f deg/s)', ...
      v.dmax, v.drate));
legend(ax.F, {'linear theory', 'command (after limit)', 'actual rudder'}, 'Location', 'northeast');
xlabel(ax.F, 'Time [s]'); ylabel(ax.F, '\delta [deg]'); grid(ax.F, 'on');
% Zoom to the rudder motion; the limit lines show once the rudder gets near them.
peak = max(abs(rad2deg([sim.delta; lin.delta])));
ylim(ax.F, min(1.15*v.dmax, max(1.4*peak, 2))*[-1 1]);

data.sim = sim; data.v = v;
set(fig, 'UserData', data);
draw_top(fig, 1);
end

function draw_top_lateral(fig, k)
% Top view that follows the boat along the track. y is drawn downward
% when positive, so "right of track" really is to the boat's right.
data = get(fig, 'UserData'); sim = data.sim; v = data.v; a = data.ax.top;
L = data.p.L;  B = data.p.B;
hull = [-L/2 -B/2; L/3 -B/2; L/2 0; L/3 B/2; -L/2 B/2];
c = cos(sim.psi(k));  s = sin(sim.psi(k));
hx = sim.x(k) + c*hull(:,1) - s*hull(:,2);
hy = sim.y(k) + s*hull(:,1) + c*hull(:,2);
xmin = sim.x(k) - 30;  xmax = sim.x(k) + 12;
ymax = max(6, 1.3*max(abs(sim.y)) + B);

cla(a); hold(a, 'on');
fill([xmin xmax xmax xmin], [-ymax -ymax ymax ymax], [0.85 0.93 1], 'EdgeColor', 'none', 'Parent', a);
plot(a, [xmin xmax], [0 0], 'k--');                          % the track
plot(a, sim.x(1:k), sim.y(1:k), 'Color', [0 0.35 0.7]);      % wake / path so far
fill(hx, hy, [0.25 0.25 0.3], 'Parent', a);
if sim.t(k) >= sim.t_dist && v.vc ~= 0                       % side-current arrow
  dir = sign(v.vc);  ax0 = sim.x(k) - 8;  y0 = -dir*0.7*ymax;  y1 = -dir*0.2*ymax;
  plot(a, [ax0 ax0], [y0 y1], 'Color', [0.85 0.4 0.1], 'LineWidth', 2);
  if dir > 0, mk = 'v'; else, mk = '^'; end        % +y is drawn downward
  plot(a, ax0, y1, mk, 'MarkerSize', 7, 'MarkerFaceColor', [0.85 0.4 0.1], ...
       'MarkerEdgeColor', [0.85 0.4 0.1]);
  text(ax0 + 1, y0, 'current', 'Parent', a, 'Color', [0.85 0.4 0.1]);
end
set(a, 'YDir', 'reverse');
axis(a, [xmin xmax -ymax ymax]); axis(a, 'equal');
xlim(a, [xmin xmax]);
title(a, sprintf('Top view   t = %4.1f s   y = %+5.2f m   \\psi = %+5.1f deg', ...
      sim.t(k), sim.y(k), rad2deg(sim.psi(k))));
xlabel(a, sprintf('along track [m]  (U = %.1f m/s, dashed = track)', sim.U));
ylabel(a, 'y [m]');
end
