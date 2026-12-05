function draw_heading_diagrams(figdir)
%DRAW_HEADING_DIAGRAMS  Clean block diagrams for the heading-control section.
%   Generates 5 diagrams that match the system simulated in andy_heading.m.
%   Figure text uses the report notation: theta heading, psi rudder,
%   r reference, d disturbance, n noise (andy_heading.m code calls them y, u).
%     1. Open loop: psi (+ d) -> Nomoto yaw rate K/(Ts+1) -> 1/s -> heading theta
%     2. Closed loop PD, 2-DOF: psi = Kp*r - K2(s)*theta, ideal sensor
%     3. Same, with compass noise n and sensor filter F(s) = 1/(tau_f*s+1)
%     4. Closed loop PID, 2-DOF: psi = K(s)*r - K2(s)*theta, with
%        K(s) = Kp + Ki/s and K2(s) = Kp + Ki/s + Kd*s/(Tn*s+1)
%        (K_PID and K2_PID in andy_heading.m)
%     5. Closed loop PI: psi = (Kp + Ki/s)(r - theta), i.e. the PID without
%        its D-term (K_PI in andy_heading.m section 5b)
%
%   The function is robust to unwritable directories: if figdir cannot be
%   created or written to, it falls back to the system temp directory.
%
%   NOTE: MATLAB's built-in 'latex' interpreter does NOT support \dfrac.
%         Always use \frac.

% ------------------------------------------------------------------
% Resolve a WRITABLE output directory
% ------------------------------------------------------------------
if nargin < 1 || isempty(figdir) || ~ischar(figdir)
    figdir = pwd;
end

figdir = resolve_writable_dir(figdir);

% ------------------------------------------------------------------
% Names and figure sizing
% ------------------------------------------------------------------
names = {'00a_bd_open_loop.png', ...
         '00b_bd_closed_pd.png', ...
         '00c_bd_closed_pd_filter.png', ...
         '00d_bd_closed_pid.png', ...
         '00e_bd_closed_pi.png'};

fig_w = 1300;
fig_h = 760;

for k = 1:numel(names)
    fig = figure('Name', sprintf('Block diagram %d', k), ...
                 'NumberTitle', 'off', ...
                 'Position', [60 60 fig_w fig_h], ...
                 'Color', 'w', ...
                 'InvertHardcopy', 'off');
    ax = axes('Parent', fig, 'Position', [0.01 0.01 0.98 0.98], 'Color', 'w');
    hold(ax, 'on');

    switch k
        case 1, diagram_open();
        case 2, diagram_closed_pd();
        case 3, diagram_closed_pd_filter();
        case 4, diagram_closed_pid();
        case 5, diagram_closed_pi();
    end

    axis(ax, 'normal');
    axis(ax, [-0.8 16.2 -5.2 6.4]);
    axis(ax, 'off');

    drawnow;
    outfile = fullfile(figdir, names{k});
    print(fig, outfile, '-dpng', '-r150');
    fprintf('Saved: %s\n', outfile);
end
end

%% ================================================================ PATH HELPER
function d = resolve_writable_dir(d)
%RESOLVE_WRITABLE_DIR  Return a directory that can actually be written to.
%   Tries d, then pwd, then tempdir. Never throws.

candidates = {d, pwd, tempdir};
for i = 1:numel(candidates)
    c = candidates{i};
    if isempty(c) || ~ischar(c), continue; end
    % Try to create if missing
    if ~exist(c, 'dir')
        try
            mkdir(c);
        catch
            continue;
        end
    end
    % Test writability with a throwaway file
    probe = fullfile(c, sprintf('.write_probe_%d.tmp', randi(1e9)));
    fid = fopen(probe, 'w');
    if fid ~= -1
        fclose(fid);
        delete(probe);
        d = c;
        return;
    end
end
% If everything failed, at least return tempdir so the caller doesn't crash
d = tempdir;
warning('draw_heading_diagrams:noWritableDir', ...
    'No writable directory found; using %s', d);
end

%% ================================================================ DIAGRAM 1
function diagram_open()
    text(8, 6.0, 'Open loop: rudder command to heading', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k');

    % Input
    text(0.0, 3.0, '$\psi$', 'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'Color', 'k', 'Interpreter', 'latex');
    text(0.0, 2.4, '(rudder)', 'FontSize', 9, 'HorizontalAlignment', 'center', ...
        'Color', 'k');
    arrow(0.5, 3, 2.65, 3);

    % Disturbance summing junction (d = equivalent rudder offset)
    sumj(3, 3);
    text(2.45, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(3.45, 3.95, '+', 'FontSize', 12, 'Color', 'k');
    arrow(3, 5.0, 3, 3.35);
    text(3, 5.35, '$d$  (wind/current)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Nomoto yaw-rate dynamics
    arrow(3.35, 3, 5.0, 3);
    box(6.5, 3, 3.0, 1.5, '$\frac{K}{Ts+1}$');

    % Output yaw rate
    arrow(8.0, 3, 9.6, 3);
    text(8.8, 3.5, '$\dot{\theta}$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Integrator: yaw rate -> heading
    box(10.8, 3, 1.8, 1.5, '$\frac{1}{s}$');

    % Output heading
    arrow(11.7, 3, 14.4, 3);
    text(15.0, 3.0, '$\theta$', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Legend
    draw_legend_box(8, 0.6, 14.6, 0.6, ...
        '\psi: rudder   |   d: disturbance (equivalent rudder offset)   |   d\theta/dt: yaw rate   |   \theta: heading');

    % Equations / notes
    text(0.0, -0.6, '$G(s)=\frac{\Theta(s)}{\Psi(s)}=\frac{K}{s(Ts+1)}$  (first-order Nomoto, $K$ and $T$ from params.m)', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -1.8, 'Rudder angle sets the steady yaw rate $K\psi$; the $\frac{1}{s}$ turns yaw rate into heading.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -2.8, 'Open loop: heading drifts under any disturbance; no feedback to reject $d$.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ======================================================= SHARED FORWARD PATH
% Diagrams 2-4 share the forward path of andy_heading.m's 2-DOF loop:
%   r -> K(s) -> (+/-) -> psi -> (+ d) -> G(s) -> theta
% fwd_label is the reference-path block (K_p for PD, K_p + K_i/s for PID);
% its right edge stays at x = 2.2 so the rest of the diagram does not move.
function forward_path_2dof(fwd_label, fwd_w, fwd_name)
    if nargin < 1, fwd_label = '$K_p$'; end
    if nargin < 2, fwd_w = 1.2; end
    xl = 2.2 - fwd_w;                     % left edge of the reference block

    % Reference and its controller
    text(xl - 0.6, 3.0, '$r$', 'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'Color', 'k', 'Interpreter', 'latex');
    arrow(xl - 0.3, 3, xl, 3);
    box(xl + fwd_w/2, 3, fwd_w, 1.3, fwd_label);
    if nargin >= 3
        text(xl + fwd_w/2, 3.95, fwd_name, 'FontSize', 11, ...
            'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    end

    % Input summing junction (feedback enters from below with a minus)
    arrow(2.2, 3, 2.85, 3);
    sumj(3.2, 3);
    text(2.55, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(3.55, 2.25, '-', 'FontSize', 16, 'Color', 'k');

    % Control input (rudder)
    arrow(3.55, 3, 5.05, 3);
    text(4.3, 3.5, '$\psi$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Disturbance summing junction
    sumj(5.4, 3);
    text(4.85, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(5.85, 3.95, '+', 'FontSize', 12, 'Color', 'k');
    arrow(5.4, 5.0, 5.4, 3.35);
    text(5.4, 5.35, '$d$  (wind/current)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Plant
    plant_split();

    % Measurement tap and output
    line_only([11.3 13.0], [3 3]);
    dot(13.0, 3);
    arrow(13.0, 3, 14.4, 3);
    text(15.0, 3.0, '$\theta$', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
end

%% ================================================================ DIAGRAM 2
function diagram_closed_pd()
    text(8, 6.0, 'Closed loop: PD on the measurement, disturbance d, ideal sensor', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k');
    forward_path_2dof();

    % Feedback path: theta -> K2(s) -> minus input of the summing junction
    line_only([13.0 13.0], [3 1]);
    arrow(13.0, 1, 10.1, 1);
    box(8.3, 1, 3.6, 1.3, '$K_2(s)=K_p+\frac{K_d s}{T_n s+1}$');
    line_only([6.5 3.2], [1 1]);
    arrow(3.2, 1, 3.2, 2.65);

    % Legend
    draw_legend_box(8, -0.7, 14.6, 0.65, ...
        'r: reference heading   |   \theta: heading   |   d\theta/dt: yaw rate   |   \psi: rudder   |   d: disturbance   |   K_2(s): PD on the measurement');

    % Equations
    text(0.0, -1.8, '$\psi = K_p\,r - K_2(s)\,\theta: \quad \frac{\Theta(s)}{R(s)}=\frac{K_p\,G(s)}{1+K_2(s)G(s)}, \;\; \frac{\Theta(s)}{D(s)}=\frac{G(s)}{1+K_2(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.0, 'PD on the measurement: a reference step gives no derivative kick ($\psi(0^+) = K_p r$).', ...
        'FontSize', 10, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.9, '$T_n$: derivative filter time constant (makes the D-term proper and noise-tolerant).', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ================================================================ DIAGRAM 3
function diagram_closed_pd_filter()
    text(8, 6.0, 'Closed loop: PD on the measurement, compass filter, sensor noise', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k');
    forward_path_2dof();

    % Feedback path with sensor noise: theta -> (+ n) -> F(s) -> K2(s) -> minus input
    line_only([13.0 13.0], [3 1.35]);
    sumj(13.0, 1);
    text(13.25, 1.6, '+', 'FontSize', 12, 'Color', 'k');
    text(13.25, 0.35, '+', 'FontSize', 12, 'Color', 'k');
    arrow(13.0, -0.6, 13.0, 0.65);
    text(13.0, -1.05, '$n$  (compass/GPS noise)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Sensor low-pass filter F(s)
    arrow(12.65, 1, 11.9, 1);
    text(12.25, 1.45, '$\theta+n$', 'FontSize', 10, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    box(10.8, 1, 2.2, 1.3, '$F(s)=\frac{1}{\tau_f s+1}$');

    % Controller on the measured heading
    arrow(9.7, 1, 8.9, 1);
    text(9.3, 1.45, '$\theta_{meas}$', 'FontSize', 10, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    box(7.1, 1, 3.6, 1.3, '$K_2(s)=K_p+\frac{K_d s}{T_n s+1}$');
    line_only([5.3 3.2], [1 1]);
    arrow(3.2, 1, 3.2, 2.65);

    % Legend
    draw_legend_box(8, -2.2, 14.6, 0.65, ...
        'r: reference   |   \theta: heading   |   d\theta/dt: yaw rate   |   \psi: rudder   |   n: noise   |   \theta_{meas}: measured   |   F(s): compass filter   |   K_2(s): PD');

    % Equations
    text(0.0, -3.2, '$\frac{\Theta(s)}{R(s)}=\frac{K_p\,G(s)}{1+K_2(s)F(s)G(s)}, \;\; \frac{\Theta(s)}{D(s)}=\frac{G(s)}{1+K_2(s)F(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -4.2, '$\frac{\Theta(s)}{N(s)}=\frac{-K_2(s)F(s)G(s)}{1+K_2(s)F(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -5.0, '$F(s)=\frac{1}{\tau_f s+1}$ is the compass/GPS filter; $T_n$ filters the D-term inside $K_2(s)$.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ================================================================ DIAGRAM 4
function diagram_closed_pid()
    text(8, 6.0, 'Closed loop: PID, integral on both paths, D on the measurement', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k');
    forward_path_2dof('$K_p+\frac{K_i}{s}$', 1.5, '$K(s)$');

    % Feedback path: theta -> K2(s) (PI + filtered D) -> minus input
    line_only([13.0 13.0], [3 1]);
    arrow(13.0, 1, 10.6, 1);
    box(8.3, 1, 4.6, 1.3, '$K_2(s)=K_p+\frac{K_i}{s}+\frac{K_d s}{T_n s+1}$');
    line_only([6.0 3.2], [1 1]);
    arrow(3.2, 1, 3.2, 2.65);

    % Legend
    draw_legend_box(8, -0.7, 14.6, 0.65, ...
        'r: reference heading   |   \theta: heading   |   d\theta/dt: yaw rate   |   \psi: rudder   |   d: disturbance   |   K(s), K_2(s): PID split over the two paths');

    % Equations
    text(0.0, -1.8, '$\psi = K(s)\,r - K_2(s)\,\theta: \quad \frac{\Theta(s)}{R(s)}=\frac{K(s)\,G(s)}{1+K_2(s)G(s)}, \;\; \frac{\Theta(s)}{D(s)}=\frac{G(s)}{1+K_2(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.0, '$K_i/s$ in the feedback $K_2(s)$ makes $\frac{\Theta(s)}{D(s)} \to 0$ as $s \to 0$: no steady heading offset from a constant $d$ (PD leaves $d/K_p$).', ...
        'FontSize', 10, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.9, '$K(s)$ and $K_2(s)$ share $K_p+\frac{K_i}{s}$, so $\frac{\Theta(s)}{R(s)} \to 1$ at DC; the D-term acts on the measurement only.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ================================================================ DIAGRAM 5
% PI acts on the error, so it is an ordinary unity-feedback loop:
%   r -> (+/-) -> e -> C(s) = Kp + Ki/s -> psi -> (+ d) -> G(s) -> theta
function diagram_closed_pi()
    text(8, 6.0, 'Closed loop: PI on the error (PID without the D-term)', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k');

    % Reference and error summing junction (unity feedback from below)
    text(0.0, 3.0, '$r$', 'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'Color', 'k', 'Interpreter', 'latex');
    arrow(0.4, 3, 1.05, 3);
    sumj(1.4, 3);
    text(0.75, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(1.75, 2.25, '-', 'FontSize', 16, 'Color', 'k');

    % Error -> PI controller
    arrow(1.75, 3, 2.7, 3);
    text(2.2, 3.5, '$e$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    box(3.5, 3, 1.6, 1.3, '$K_p+\frac{K_i}{s}$');
    text(3.5, 3.95, '$C(s)$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Rudder command
    arrow(4.3, 3, 5.05, 3);
    text(4.65, 3.5, '$\psi$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Disturbance summing junction
    sumj(5.4, 3);
    text(4.85, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(5.85, 3.95, '+', 'FontSize', 12, 'Color', 'k');
    arrow(5.4, 5.0, 5.4, 3.35);
    text(5.4, 5.35, '$d$  (wind/current)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Plant
    plant_split();

    % Measurement tap and output
    line_only([11.3 13.0], [3 3]);
    dot(13.0, 3);
    arrow(13.0, 3, 14.4, 3);
    text(15.0, 3.0, '$\theta$', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Unity feedback (ideal sensor)
    line_only([13.0 13.0], [3 1]);
    line_only([13.0 1.4], [1 1]);
    arrow(1.4, 1, 1.4, 2.65);

    % Legend
    draw_legend_box(8, -0.7, 14.6, 0.65, ...
        'r: reference heading   |   e: heading error   |   \theta: heading   |   d\theta/dt: yaw rate   |   \psi: rudder   |   d: disturbance   |   C(s): PI');

    % Equations
    text(0.0, -1.8, '$\psi = C(s)\,(r-\theta): \quad \frac{\Theta(s)}{R(s)}=\frac{C(s)\,G(s)}{1+C(s)G(s)}, \;\; \frac{\Theta(s)}{D(s)}=\frac{G(s)}{1+C(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.0, 'Characteristic equation $T s^3 + s^2 + K K_p s + K K_i = 0$: stable only for $K_i < K_p/T$ (Routh).', ...
        'FontSize', 10, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.9, 'Same as the PID diagram with $K_d = 0$: then $K(s) = K_2(s) = C(s)$ and the 2-DOF loop reduces to error feedback.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ===================================================== SHARED PLANT (G = K/(s(Ts+1)))
% Plant drawn as Nomoto yaw-rate dynamics then the integrator, so the yaw
% rate theta-dot is visible; the dashed box marks G(s) used in the equations.
%   psi + d -> K/(Ts+1) -> theta_dot -> 1/s -> theta     (spans x = 5.75 .. 11.3)
function plant_split()
    rectangle('Position', [6.35, 1.95, 5.2, 2.1], 'LineStyle', '--', ...
        'LineWidth', 1.0, 'EdgeColor', [0.4 0.4 0.4]);
    text(8.95, 4.35, '$G(s)=\frac{K}{s(Ts+1)}$', 'FontSize', 10.5, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    arrow(5.75, 3, 6.6, 3);
    box(7.6, 3, 2.0, 1.5, '$\frac{K}{Ts+1}$');
    arrow(8.6, 3, 9.9, 3);
    text(9.25, 3.5, '$\dot{\theta}$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    box(10.6, 3, 1.4, 1.5, '$\frac{1}{s}$');
end

%% ================================================================ HELPERS
function box(x, y, w, h, label)
    rectangle('Position', [x - w/2, y - h/2, w, h], ...
        'LineWidth', 1.6, ...
        'FaceColor', [0.85 0.93 1.00], ...
        'EdgeColor', 'k');
    text(x, y, label, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 10, ...
        'Color', 'k', ...
        'Interpreter', 'latex');
end

function draw_legend_box(xc, yc, w, h, legend_str)
    rectangle('Position', [xc - w/2, yc - h/2, w, h], ...
        'LineWidth', 1.0, ...
        'FaceColor', 'w', ...
        'EdgeColor', [0.5 0.5 0.5], ...
        'Curvature', 0.1);
    text(xc, yc, legend_str, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 8.5, ...
        'Color', 'k', ...
        'Interpreter', 'tex');
end

function sumj(x, y)
    r = 0.35;
    rectangle('Position', [x - r, y - r, 2*r, 2*r], ...
        'Curvature', [1 1], ...
        'LineWidth', 1.6, ...
        'FaceColor', 'w', ...
        'EdgeColor', 'k');
end

function dot(x, y)
    plot(x, y, 'k.', 'MarkerSize', 22);
end

function line_only(xs, ys)
    plot(xs, ys, 'k-', 'LineWidth', 1.6);
end

function arrow(x1, y1, x2, y2)
    hl = 0.22; hw = 0.10;
    u = [x2 - x1, y2 - y1]; u = u / norm(u);
    base = [x2, y2] - hl*u;
    perp = [-u(2), u(1)];
    plot([x1 base(1)], [y1 base(2)], 'k-', 'LineWidth', 1.6);
    fill([x2, base(1) + hw*perp(1), base(1) - hw*perp(1)], ...
         [y2, base(2) + hw*perp(2), base(2) - hw*perp(2)], ...
         'k', 'EdgeColor', 'k');
end