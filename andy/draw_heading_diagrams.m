function draw_heading_diagrams(figdir)
%DRAW_HEADING_DIAGRAMS  Clean block diagrams for the heading-control section.
%   Generates 3 diagrams:
%     1. Open loop: rudder command (+ disturbance) -> yaw dynamics -> heading
%     2. Closed loop: forward PD K(s), disturbance torque, ideal sensor
%     3. Closed loop: forward PD K(s), plus compass filter 1/(tau_f*s+1) and noise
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
         '00c_bd_closed_pd_filter.png'};

fig_w = 1300;
fig_h = 760;

for k = 1:3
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
    text(0.0, 3.0, '$u$', 'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'Color', 'k', 'Interpreter', 'latex');
    text(0.0, 2.4, '(rudder)', 'FontSize', 9, 'HorizontalAlignment', 'center', ...
        'Color', 'k');
    arrow(0.5, 3, 2.65, 3);

    % Disturbance summing junction
    sumj(3, 3);
    text(2.45, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(3.45, 3.95, '+', 'FontSize', 12, 'Color', 'k');
    arrow(3, 5.0, 3, 3.35);
    text(3, 5.35, '$T_d$  (wind/current)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Plant G(s)
    arrow(3.35, 3, 5.0, 3);
    box(6.5, 3, 3.0, 1.5, '$G(s)=\frac{1}{Is+b}$');

    % Output yaw rate
    arrow(8.0, 3, 9.6, 3);
    text(8.8, 3.5, '$\omega$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Integrator
    box(10.8, 3, 1.8, 1.5, '$\frac{1}{s}$');

    % Output heading
    arrow(11.7, 3, 14.4, 3);
    text(15.0, 3.0, '$\theta$', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Legend
    draw_legend_box(8, 0.6, 14.6, 0.6, ...
        'u: rudder   |   T_d: wind/current   |   G(s): yaw dynamics   |   \omega: yaw rate   |   \theta: heading');

    % Equations / notes
    text(0.0, -0.6, '$G(s)=\frac{\omega(s)}{U(s)}=\frac{1}{Is+b}, \;\; \frac{\theta(s)}{U(s)}=\frac{1}{s(Is+b)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -1.8, 'Nomoto form: $G(s)=\frac{K}{Ts+1}$ with $K=\frac{1}{b}$, $T=\frac{I}{b}$', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -2.8, 'Open loop: heading drifts under any disturbance; no feedback to reject $T_d$.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ================================================================ DIAGRAM 2
function diagram_closed_pd()
    text(8, 6.0, 'Closed loop: forward PD $K(s)$, disturbance $T_d$, ideal sensor', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Reference
    text(0.0, 3.0, '$r$', 'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'Color', 'k', 'Interpreter', 'latex');
    arrow(0.7, 3, 1.05, 3);

    % Forward controller K(s)
    box(2.2, 3, 2.4, 1.5, '$K(s)=K_p+\frac{K_d s}{T_n s+1}$');

    % Input summing junction
    arrow(3.4, 3, 3.65, 3);
    sumj(4, 3);
    text(3.45, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(4.4, 2.25, '-', 'FontSize', 16, 'Color', 'k');

    % Control input
    arrow(4.35, 3, 6.05, 3);
    text(5.2, 3.5, '$u$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Disturbance summing junction
    sumj(6.4, 3);
    text(5.85, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(6.85, 3.95, '+', 'FontSize', 12, 'Color', 'k');
    arrow(6.4, 5.0, 6.4, 3.35);
    text(6.4, 5.35, '$T_d$  (wind/current)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Plant
    arrow(6.75, 3, 7.5, 3);
    box(9, 3, 3.0, 1.5, '$G(s)=\frac{1}{Is+b}$');

    % Measurement tap
    line_only([10.5 12.0], [3 3]);
    dot(12.0, 3);
    arrow(12.0, 3, 14.4, 3);
    text(15.0, 3.0, '$\theta$', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Feedback path (unity)
    line_only([12.0 12.0], [3 1]);
    line_only([12.0 4.0], [1 1]);
    arrow(4.0, 1, 4.0, 2.65);

    % Legend
    draw_legend_box(8, -0.7, 14.6, 0.65, ...
        'r: reference heading   |   \theta: output heading   |   u: rudder   |   T_d: disturbance   |   K(s): forward PD');

    % Equations
    text(0.0, -1.8, '$\frac{\theta(s)}{R(s)}=\frac{K(s)G(s)}{1+K(s)G(s)}, \;\; \frac{\theta(s)}{T_d(s)}=\frac{G(s)}{1+K(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.0, 'Forward PD (filtered): $K(s)=K_p+\frac{K_d s}{T_n s+1}$', ...
        'FontSize', 10, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -3.9, '$T_n$: derivative filter time constant (makes the D-term proper and noise-tolerant).', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
end

%% ================================================================ DIAGRAM 3
function diagram_closed_pd_filter()
    text(8, 6.0, 'Closed loop: PD forward, compass filter, sensor noise', ...
        'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Color', 'k');

    % Reference
    text(0.0, 3.0, '$r$', 'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'Color', 'k', 'Interpreter', 'latex');
    arrow(0.7, 3, 1.05, 3);

    % Forward controller K(s)
    box(2.2, 3, 2.4, 1.5, '$K(s)=K_p+\frac{K_d s}{T_n s+1}$');

    % Input summing junction
    arrow(3.4, 3, 3.65, 3);
    sumj(4, 3);
    text(3.45, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(4.4, 2.25, '-', 'FontSize', 16, 'Color', 'k');

    % Control input
    arrow(4.35, 3, 6.05, 3);
    text(5.2, 3.5, '$u$', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Disturbance summing junction
    sumj(6.4, 3);
    text(5.85, 3.55, '+', 'FontSize', 12, 'Color', 'k');
    text(6.85, 3.95, '+', 'FontSize', 12, 'Color', 'k');
    arrow(6.4, 5.0, 6.4, 3.35);
    text(6.4, 5.35, '$T_d$  (wind/current)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Plant
    arrow(6.75, 3, 7.5, 3);
    box(9, 3, 3.0, 1.5, '$G(s)=\frac{1}{Is+b}$');

    % Measurement tap
    line_only([10.5 12.0], [3 3]);
    dot(12.0, 3);
    arrow(12.0, 3, 14.4, 3);
    text(15.0, 3.0, '$\theta$', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Feedback path with sensor noise
    line_only([12.0 12.0], [3 1.35]);
    sumj(12.0, 1);
    text(12.25, 1.6, '+', 'FontSize', 12, 'Color', 'k');
    text(12.25, 0.35, '+', 'FontSize', 12, 'Color', 'k');
    arrow(12.0, -0.6, 12.0, 0.65);
    text(12.0, -1.05, '$n$  (compass/GPS noise)', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');

    % Sensor low-pass filter F(s)
    arrow(11.65, 1, 10.55, 1);
    text(11.1, 1.45, '$\theta+n$', 'FontSize', 10, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    box(9.4, 1, 2.4, 1.3, '$F(s)=\frac{1}{\tau_f s+1}$');

    % Feedback path continues to the input summing junction
    arrow(8.2, 1, 7.2, 1);
    text(7.7, 1.45, '$\theta_{meas}$', 'FontSize', 10, ...
        'HorizontalAlignment', 'center', 'Color', 'k', 'Interpreter', 'latex');
    line_only([7.2 4.0], [1 1]);
    arrow(4.0, 1, 4.0, 2.65);

    % Legend
    draw_legend_box(8, -2.2, 14.6, 0.65, ...
        'r: reference   |   \theta: output   |   n: noise   |   \theta_{meas}: measured   |   F(s): compass filter   |   K(s): forward PD');

    % Equations
    text(0.0, -3.2, '$\frac{\theta(s)}{R(s)}=\frac{K(s)G(s)}{1+K(s)F(s)G(s)}, \;\; \frac{\theta(s)}{T_d(s)}=\frac{G(s)}{1+K(s)F(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -4.2, '$\frac{\theta(s)}{N(s)}=\frac{-K(s)F(s)G(s)}{1+K(s)F(s)G(s)}$', ...
        'FontSize', 10.5, 'Color', 'k', 'Interpreter', 'latex');
    text(0.0, -5.0, '$F(s)=\frac{1}{\tau_f s+1}$ is the compass/GPS filter; $T_n$ filters the D-term inside $K(s)$.', ...
        'FontSize', 9.5, 'Color', 'k', 'Interpreter', 'latex');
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