function boat_sim_isaac()
%BOAT_SIM_ISAAC  boat_sim with extra tools for testing PI and PID gains.
%   (Interactive position-control simulator for the GARC USV.)
%   Run:  boat_sim_isaac     (if you paste this into boat_sim.m instead,
%   change the first line to 'function boat_sim()')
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
%      disturbance F_dist switches on at t = tdist (slider, default 30 s).
%   5. The dashed line is the same simulation WITHOUT the thrust limit,
%      i.e. what the linear analysis predicts. Where the two lines differ,
%      saturation is changing the answer.
%
%   [NEW] ADDITIONS FOR TESTING PI AND PID GAINS (marked [NEW] below):
%   - Preset buttons: PI damped, PI stiff and PID A load Kp, Ki, Kd at once.
%   - Ki slider range and number format fit small PI gains and let you pass
%     the Routh stability limit; command r can go to 0 (disturbance-only test).
%   - Sliders for the disturbance time and the simulation length, so slow
%     PI responses can settle before the disturbance arrives.
%   - Spec readout (top right of the thrust plot): overshoot, 5% settling,
%     peak thrust, disturbance peak and recovery, phase margin, Ki limit and
%     closed-loop stability.
%   - "Hold run" keeps the current response on the plot so a second set of
%     gains can be compared against it; "Clear held" removes it.
%   - Explicit colours: everything is black text on white/light-grey, so the
%     figure is readable in MATLAB's light AND dark themes (in the dark theme
%     the default text is light, which made white-background boxes unreadable).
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
% [NEW] Kp/Kd/Ki use %.4g so 0.0065 displays correctly; Ki max 700 passes the
% 571 limit of Design A; r min 0 allows a disturbance-only test; two new rows
% (tdist, Tend) set when the disturbance arrives and how long to simulate.
S = {
  'Kp',    'Kp  [N/m]',            0,    3000, 500,      '%.4g'
  'Kd',    'Kd  [N s/m]',          0,    5000, 1285,     '%.4g'
  'Ki',    'Ki  [N/(m s)]',        0,    700,  0,        '%.4g'
  'm',     'Mass m [kg]',          1000, 4000, p.m,      '%.0f'
  'd',     'Drag d [N s/m]',       50,   400,  p.d,      '%.0f'
  'Fd',    'Disturbance [N]',     -800,  800,  p.F_dist, '%.0f'
  'r',     'Command r [m]',        0,    40,   5,        '%.1f'
  'Fmax',  'Thrust limit [N]',     500,  8000, p.F_max,  '%.0f'
  'tdist', 'Disturbance on [s]',   5,    300,  30,       '%.0f'
  'Tend',  'Sim length [s]',       30,   400,  90,       '%.0f'
};

fig = figure('Name', 'Oh B-Rudder: GARC position control', ...
             'NumberTitle', 'off', 'Color', 'w', 'Position', [60 60 1200 720]);

% ---- Axes: position, thrust, top-down view
ax.x   = axes('Parent', fig, 'Position', [0.07 0.58 0.55 0.36]);
ax.F   = axes('Parent', fig, 'Position', [0.07 0.10 0.55 0.36]);
ax.top = axes('Parent', fig, 'Position', [0.68 0.62 0.29 0.32]);

% [NEW] Force a light, readable palette whatever the MATLAB theme is.
try, set(fig, 'Theme', 'light'); catch, end      % R2025a+ only; ignored elsewhere
for a = [ax.x ax.F ax.top]
  set(a, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
  try, set(a, 'GridColor', 'k'); catch, end
end

% ---- Sliders down the right-hand side
% [NEW] row spacing 0.047 (was 0.058) so ten rows fit above the buttons
h.sl = struct(); h.txt = struct();
for k = 1:size(S, 1)
  y = 0.52 - (k-1)*0.047;
  uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.68 y+0.022 0.17 0.025], 'String', S{k,2}, ...
            'HorizontalAlignment', 'left', 'BackgroundColor', 'w', 'ForegroundColor', 'k');
  h.txt.(S{k,1}) = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.88 y+0.022 0.09 0.025], 'String', sprintf(S{k,6}, S{k,5}), ...
            'HorizontalAlignment', 'right', 'BackgroundColor', 'w', 'ForegroundColor', 'k');
  h.sl.(S{k,1}) = uicontrol(fig, 'Style', 'slider', 'Units', 'normalized', ...
            'Position', [0.68 y 0.29 0.022], 'Min', S{k,3}, 'Max', S{k,4}, ...
            'Value', S{k,5}, 'Callback', @(~,~) update(fig));
end
h.play = uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'ForegroundColor', 'k', 'BackgroundColor', [0.94 0.94 0.94], 'String', 'Play', ...
          'Position', [0.68 0.04 0.09 0.045], 'Callback', @(~,~) play_pressed(fig));
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'ForegroundColor', 'k', 'BackgroundColor', [0.94 0.94 0.94], 'String', 'Save GIF', ...
          'Position', [0.78 0.04 0.09 0.045], ...
          'Callback', @(~,~) animate(fig, fullfile(here, 'boat_sim.gif')));
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'ForegroundColor', 'k', 'BackgroundColor', [0.94 0.94 0.94], 'String', 'Reset', ...
          'Position', [0.88 0.04 0.09 0.045], 'Callback', @(~,~) reset_sliders(fig));

% ---- [NEW] Preset buttons: load [Kp Ki Kd] for the designs we compare
presets = {'PI damped', [8 0.0065 0]
           'PI stiff',  [500 2 0]
           'PID A',     [700 15 1600]};
for k = 1:size(presets, 1)
  uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'ForegroundColor', 'k', 'BackgroundColor', [0.94 0.94 0.94], 'String', presets{k,1}, ...
            'Position', [0.07 + (k-1)*0.11, 0.005, 0.10, 0.035], ...
            'Callback', @(~,~) apply_preset(fig, presets{k,2}));
end
% ---- [NEW] Hold / clear a run for side-by-side comparison
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'ForegroundColor', 'k', 'BackgroundColor', [0.94 0.94 0.94], 'String', 'Hold run', ...
          'Position', [0.40 0.005 0.10 0.035], 'Callback', @(~,~) hold_run(fig, true));
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', 'ForegroundColor', 'k', 'BackgroundColor', [0.94 0.94 0.94], 'String', 'Clear held', ...
          'Position', [0.51 0.005 0.10 0.035], 'Callback', @(~,~) hold_run(fig, false));

data.S = S; data.h = h; data.ax = ax; data.p = p;
data.play_id = 0;   % bumped to cancel a running animation (see animate)
data.held = [];     % [NEW] a stored run for comparison (empty = none)
set(fig, 'UserData', data);
update(fig);
end

% =========================================================================
function v = read_sliders(fig)
% Read every slider into a struct and refresh its numeric label.
data = get(fig, 'UserData');
for k = 1:size(data.S, 1)
  f = data.S{k,1};
  v.(f) = get(data.h.sl.(f), 'Value');
  set(data.h.txt.(f), 'String', sprintf(data.S{k,6}, v.(f)));
end
end

function reset_sliders(fig)
data = get(fig, 'UserData');
for k = 1:size(data.S, 1)
  set(data.h.sl.(data.S{k,1}), 'Value', data.S{k,5});
end
update(fig);
end

% [NEW] Set Kp, Ki, Kd together. g = [Kp Ki Kd]; values are clamped to each
% slider's range so a preset can never error.
function apply_preset(fig, g)
data = get(fig, 'UserData');
nm = {'Kp', 'Ki', 'Kd'};
for k = 1:3
  sl = data.h.sl.(nm{k});
  set(sl, 'Value', min(max(g(k), get(sl, 'Min')), get(sl, 'Max')));
end
update(fig);
end

% [NEW] Keep (keep = true) or drop (keep = false) a run to overlay later.
function hold_run(fig, keep)
data = get(fig, 'UserData');
if keep, data.held = data.sim; else, data.held = []; end
set(fig, 'UserData', data);
update(fig);
end

% =========================================================================
function out = simulate(v, use_limit)
%SIMULATE  Closed-loop boat simulation. use_limit = false skips saturation.
% [NEW] run length and disturbance time come from sliders; the step grows
% for long runs so the slider stays responsive.
dt = max(0.02, v.Tend/6000);  t = (0:dt:v.Tend)';  N = numel(t);
t_dist = v.tdist;                    % disturbance switches on here [s]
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
end

% =========================================================================
function update(fig)
stop_playback(fig);            % new physics: cancel any animation and restart at t = 0
data = get(fig, 'UserData');
v = read_sliders(fig);
sim = simulate(v, true);       % real boat (thrust limited)
lin = simulate(v, false);      % linear-theory prediction
ax = data.ax;

% Position vs time
cla(ax.x); hold(ax.x, 'on');
plot(ax.x, lin.t, lin.x, '--', 'Color', [0.6 0.6 0.6]);
plot(ax.x, sim.t, sim.x, 'LineWidth', 2, 'Color', [0 0.35 0.7]);
plot(ax.x, [0 sim.t(end)], [v.r v.r], 'k:');
labels = {'linear theory (no thrust limit)', 'simulated boat', 'command'};
if isfield(data, 'held') && ~isempty(data.held)      % [NEW] overlay the held run
  plot(ax.x, data.held.t, data.held.x, 'LineWidth', 1.5, 'Color', [0.1 0.55 0.25]);
  labels{end+1} = 'held run';
end
yl = get(ax.x, 'YLim');
plot(ax.x, [sim.t_dist sim.t_dist], yl, 'Color', [0.85 0.4 0.1]);
text(sim.t_dist + 1, yl(1) + 0.1*diff(yl), 'disturbance on', 'Parent', ax.x, ...
     'Color', [0.85 0.4 0.1]);
if v.r > 0
  mt = step_metrics(sim.t(sim.t < sim.t_dist), sim.x(sim.t < sim.t_dist), v.r);
  title(ax.x, sprintf('Position   (overshoot %.0f%%, 2%% settling %.1f s, final error %.2f m)', ...
        mt.overshoot_pct, mt.settling_time, v.r - sim.x(end)));
else   % [NEW] r = 0: disturbance-only test, so step metrics do not apply
  title(ax.x, sprintf('Position   (command r = 0: disturbance test, final error %.2f m)', ...
        v.r - sim.x(end)));
end
ylabel(ax.x, 'x [m]'); grid(ax.x, 'on');
lg = legend(ax.x, labels, 'Location', 'southeast');
try, set(lg, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', [0.5 0.5 0.5]); catch, end
black_text(ax.x);

% Thrust vs time
cla(ax.F); hold(ax.F, 'on');
plot(ax.F, lin.t, lin.F/1e3, '--', 'Color', [0.6 0.6 0.6]);
plot(ax.F, sim.t, sim.F/1e3, 'LineWidth', 2, 'Color', [0 0.35 0.7]);
plot(ax.F, [0 sim.t(end)],  [v.Fmax v.Fmax]/1e3, 'r--');
plot(ax.F, [0 sim.t(end)], -[v.Fmax v.Fmax]/1e3, 'r--');
title(ax.F, 'Thrust command (red dashed = engine limit)');
xlabel(ax.F, 'Time [s]'); ylabel(ax.F, 'F [kN]'); grid(ax.F, 'on');
black_text(ax.F);
% [NEW] spec readout box
text(0.55, 0.98, spec_report(sim, v), 'Parent', ax.F, 'Units', 'normalized', ...
     'VerticalAlignment', 'top', 'FontName', 'Courier', 'FontSize', 8, ...
     'Color', 'k', 'BackgroundColor', 'w', 'EdgeColor', [0.7 0.7 0.7]);

data.sim = sim; data.v = v;
set(fig, 'UserData', data);
draw_top(fig, 1);
end

% =========================================================================
% [NEW] Spec readout for the current sliders (the real, thrust-limited boat).
% Specs: overshoot < 10 %, 5 % settling < 15 s, peak thrust < F_max,
% disturbance peak < 0.3 m, phase margin > 60 deg.
% Notes: settling and overshoot use the window BEFORE the disturbance, so set
% 'Disturbance on' later than the settling time (PI damped needs about 100 s).
% The disturbance lines only appear when the disturbance is non-zero, and they
% measure error from the command, so they are only clean when the command
% response has settled first (or with r = 0).
function str = spec_report(sim, v)
t = sim.t;  x = sim.x;  F = sim.F;  td = sim.t_dist;  dt = t(2) - t(1);
pre = t < td;   out = {};
if v.r > 0
  os = max(0, (max(x(pre)) - v.r)/v.r*100);
  tl = max([0; t(pre & (abs(x - v.r) > 0.05*v.r))]);   % last time outside the 5% band
  ts5 = tl + dt;
  if tl >= t(find(pre, 1, 'last')), ts5 = Inf; end     % never settled before td
  out{end+1} = sprintf('Overshoot  %6.1f %%   %s', os, pf(os < 10));
  out{end+1} = sprintf('5%% settle  %6.1f s   %s', ts5, pf(ts5 < 15));
end
Fpk = max(abs(F(pre)));
out{end+1} = sprintf('Peak thrust %5.0f N   %s', Fpk, pf(Fpk < v.Fmax - 1e-6));
post = t >= td;
if v.Fd ~= 0 && any(post)
  tr = t(post);  dev = abs(x(post) - v.r);
  tl = max([0; tr(dev > 0.05)]);   rec = max(0, tl + dt - td);
  if tl >= tr(end), rec = Inf; end
  out{end+1} = sprintf('Dist. peak %6.2f m   %s', max(dev), pf(max(dev) < 0.3));
  out{end+1} = sprintf('Back <5 cm %6.1f s', rec);
end
w = logspace(-3, 1, 4000);   s = 1i*w;                  % phase margin of the loop gain
L = (v.Kd*s.^2 + v.Kp*s + v.Ki) ./ (v.m*s.^3 + v.d*s.^2);
idx = find(abs(L(1:end-1)) > 1 & abs(L(2:end)) <= 1, 1, 'last');
if isempty(idx), PM = NaN; else, PM = mod(angle(L(idx))*180/pi + 360, 360) - 180; end
out{end+1} = sprintf('Phase margin %5.1f deg %s', PM, pf(PM > 60));
rts = roots([v.m, v.d + v.Kd, v.Kp, v.Ki]);            % m s^3 + (d+Kd) s^2 + Kp s + Ki
st = 'UNSTABLE';  if all(real(rts) < 0), st = 'stable'; end
out{end+1} = sprintf('Ki limit %.4g -> %s', (v.d + v.Kd)*v.Kp/v.m, st);
str = strjoin(out, char(10));
end

function s = pf(c)
if c, s = 'PASS'; else, s = 'FAIL'; end
end

% [NEW] Titles and axis labels in black (they default to the theme's text colour).
function black_text(a)
set(get(a, 'Title'),  'Color', 'k');
set(get(a, 'XLabel'), 'Color', 'k');
set(get(a, 'YLabel'), 'Color', 'k');
end

% =========================================================================
function draw_top(fig, k)
% Top-down view of the boat at time index k.
data = get(fig, 'UserData'); sim = data.sim; v = data.v; a = data.ax.top;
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
axis(a, [xmin xmax -6 6]); axis(a, 'equal'); set(a, 'YTick', []);
xlim(a, [xmin xmax]);
title(a, sprintf('Top view   t = %4.1f s   x = %5.2f m', sim.t(k), sim.x(k)));
xlabel(a, 'x [m]   (orange buoy = target)');
black_text(a);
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
dts = data.sim.t(2) - data.sim.t(1);                       % [NEW] step size varies with sim length
idx = 1:max(1, round(0.2/dts)):numel(data.sim.t);          % every 0.2 s of sim time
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
