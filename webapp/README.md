# Surge PID tuner (web app)

Interactive PI/PID tuning page for the boat's forward-position (surge) loop,
styled to look like the course's GroupWork 11F PID app (dark theme, right-hand nav). All code is original.

**Open `index.html` in any modern browser** (`index.html#q1` … `#q9` open a problem directly). There is no build step. Plotly, KaTeX and
jsPDF load from CDNs, so the page needs an internet connection.

## What it models

| Item | Value | Source |
| --- | --- | --- |
| Plant | X/F = 1/(m s² + d s) | `chris/chris_position_ss.m` |
| m, P, v_max, η | 2177 kg, 149 kW, 20.6 m/s, 0.5 | `shared/params.m` |
| F_max = η P / v_max | 3616.5 N | `shared/params.m` |
| d = F_max / v_max | 175.56 N·s/m | `shared/params.m` |
| F_dist | 200 N | `shared/params.m` |

The controller, thrust limit, anti-windup and integrator are ported from the
Surge mode of `sim/boat_sim.m`:

- F = Kp·e + Ki·∫e dt − Kd·ẋ: the derivative acts on the measurement, so a step gives no derivative kick.
- F is clipped to ±F_max. The integral stops while the thrust is clipped (clamping anti-windup).
- RK4 with a fixed 0.02 s step.

The closed loop is X/R = (Kp s + Ki) / (m s³ + (d+Kd) s² + Kp s + Ki). It is stable
when Ki < (d+Kd)·Kp/m and all coefficients are positive.

**If `shared/params.m` changes, update the `BOAT` block at the top of the script in `index.html`.**
The page cannot read `.m` files.

## Problems (student worksheet)

The nav is Intro, then nine problem pages, then Submission, as in the GroupWork apps: P only, Add D, Add I,
Stability limit, Thrust limit, Windup, Dominant-pole design, Compare, Reflect. There is no separate app page: Problems 1–8
each show the tuner (one shared instance, so gains carry over between problems) with CAPTURE FIGURE. Each page has
the prompt and answer boxes. Problems 1, 4 and 7 take photo uploads; Problem 7 checks hand-computed
gains against the polynomial match; Problem 8 builds a P / PD / PID table from the tuner. Answers, captures and photos are saved in the
browser (localStorage). Links like `index.html#q4` open a problem directly. The tuner has thrust-limit and anti-windup checkboxes
(both on by default, matching `boat_sim.m`).

## Features

- Two design modes: manual Kp/Ki/Kd, or dominant poles (ζ, ωn, p₃ → gains).
- Live pole/zero map, with the region where a 2nd-order pair would meet the specs shaded.
- Step response, both with the thrust limit and linear (no limit).
- Commanded vs applied thrust, with ±F_max shown.
- Disturbance response (r = 0, constant F_dist), with the Ki = 0 offset F_dist/Kp for reference.
- Editable specs with live PASS/FAIL:
  - Overshoot and 2% settling are measured on the simulated boat, with the limit on.
  - The thrust check uses the commanded thrust before the limit, so a pass means the engine never saturates.
- PDF export (US Letter): a summary page with gains, poles, Routh bound and spec table, then the four plots.

## Default gains

Kp = 700 N/m, Ki = 5 N/(m·s), Kd = 1500 N·s/m. These came from a MATLAB grid search on the
linear model for gains that pass the default specs with a 5 m step. With the derivative
on the measurement, peak thrust is Kp·r at t = 0, so Kp ≤ F_max/r ≈ 723 N/m.

## Self-test

Open `index.html?selftest`. Results appear at the bottom of the page. The checks:

- The constants and two simulated cases match MATLAB R2026a, using a port of `boat_sim.m`'s `simulate` and `shared/step_metrics.m`:
  - default gains: OS 7.3175 %, ts 12.42 s
  - saturated case (Kp 2000, Ki 100, Kd 3000, r 10 m): OS 5.3923 %, ts 16.00 s
- Pole sum and product agree with the polynomial coefficients (Vieta).
- The Routh bound agrees with the computed root locations just below and just above it.
- The dominant-pole formulas place the poles where requested.
- The disturbance offset is F_dist/Kp with Ki = 0, and goes to 0 with Ki > 0.
- Anti-windup on/off matches MATLAB (Kp 700, Ki 100, Kd 1500, r 30 m: OS 15.39 % with, 64.24 % without).
- Problem pages: tuner moves between pages, capture, Problem 7 check, Problem 8 table, save/restore round trip.
- The full PDF builds.

## Publishing on claude.ai

The same `index.html` runs as a claude.ai artifact. That viewer adds its own `<html>`/`<head>`/`<body>` wrapper
and blocks KaTeX's stylesheet, so publish a copy with those lines removed:

```sh
sed -e '/^<!DOCTYPE html>$/d' -e '/^<html lang="en">$/d' -e '/^<head>$/d' -e '/^<\/head>$/d' \
    -e '/^<body>$/d' -e '/^<\/body>$/d' -e '/^<\/html>$/d' -e '/^<meta charset="utf-8">$/d' \
    -e '/^<meta name="viewport"/d' -e '/id="katexCss">$/d' index.html > oh-b-rudder.html
```

Without the stylesheet the math renders as MathML. Publish with the `downloads` capability: EXPORT PDF uses it
to hand the PDF to the viewer, since artifact pages can't start downloads themselves. Opened as a plain file, the
page downloads the PDF directly.
