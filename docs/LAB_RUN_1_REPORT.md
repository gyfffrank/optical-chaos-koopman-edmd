# Lab run 1: measured feedback loops

Bench run `phys451-feedback-1`, 7 December 2026. Seven loops of 1000 iterations
each, at gains 0.5, 1.0, 1.4, 1.9 (run folder `fA`) and 2.0, 2.5, 2.6 (`fB`),
with b = 0, exposure 200 us, settling time 0.05 s.

Numbers are in `results/lab_run_1/lab_analysis_summary.txt`. The analysis is
`matlab -batch "setupProject(); run_lab_analysis();"`. It reads the measurement
files `lab_runs/fA/*.mat` and `lab_runs/fB/*.mat`, which are not part of this
repository; without them the script stops with an error.

## Summary

- The bench realises the map. All 6993 measured pairs lie on x -> cos(g x) to
  an rms of 0.05 to 0.06 in x.
- The scatter is one frame of measurement noise, 0.051 in x, Gaussian, with no
  memory of the previous pattern.
- The measured states sit where the ideal map with that noise puts them: fixed
  point at g = 0.5 and 1.0, period 2 at 1.4, noisy bands at 1.9 and 2.0, and a
  filled interval at 2.5 and 2.6.
- The noise hides the fine structure. The period-4 orbit at g = 1.9 shows only
  as a correlation, and the period-4 window of the ideal map at g = 2.6 is
  gone: that loop looks like the chaotic one at 2.5.
- Drift between phase scans biased x by up to 0.036. In `fA` the mean level and
  the fringe amplitude both fell about 6 % in 67 minutes. `fB` was stable to
  2 %.
- EDMD fitted to the measured series predicts one step ahead at the noise
  floor. Its eigenvalues lie inside the unit circle where the ideal map has
  roots of unity, because the noise destroys phase memory.

## Figures

### 1. The measured map

![Return maps](../results/lab_run_1/lab_return_maps.png)

Each panel holds every pair (x_n, x_n+1) of one loop. The black line is
cos(g x), with no fitted parameter. The red dashed line is the bench map fitted
to the pairs. The last panel is the residual of all loops after that fit.

### 2. The bifurcation picture

![Bifurcation diagram](../results/lab_run_1/lab_bifurcation.png)

Grey: the ideal map. Orange: the ideal map with Gaussian noise of 0.051 added
at every step. Blue: the measured states after the first 100 iterations.

![Time series](../results/lab_run_1/lab_time_series.png)

The grey line iterates the ideal map from the measured first point. The last
panel shows the whole g = 1.4 loop: the period-2 orbit changes phase three
times.

### 3. Drift

![Drift](../results/lab_run_1/lab_drift.png)

Top: A, B and delta of the nine phase scans, with standard errors. Grey bands
are the loops. Bottom: the mean residual of each loop in blocks of 50
iterations, against what a linear change of A, B and delta between the scan
before and the scan after would give.

### 4. Noise

![Noise](../results/lab_run_1/lab_noise.png)

### 5. EDMD on the measured series

![EDMD spectra](../results/lab_run_1/lab_edmd_spectra.png)

![EDMD forecasts](../results/lab_run_1/lab_edmd_forecast.png)

![EDMD degree](../results/lab_run_1/lab_edmd_degree.png)

## What was measured

In the loop the next phase is computed from the measured x_n. The pair
(x_n, x_n+1) is therefore an exact sample of the bench map, and

    r_n = x_(n+1) - cos(b + g x_n)

holds one frame of measurement noise plus whatever A, B and delta moved since
the phase scan. Noise is fed back, so the loop is a noisy map, not a noisy
observation of a clean orbit.

The frame logs hold 4735 frames for `fA` and 3588 for `fB`. None is flagged
stale or saturated. The largest sample in the ROI window was 3198 DN against
the 3900 DN limit.

## The map and the orbits

| g | Ideal attractor | Mean r | rms r | Measured std | Noisy-model std | Lag 1, 2, 4 autocorrelation, measured | Same, noisy model |
|---|---|---|---|---|---|---|---|
| 0.5 | fixed point 0.900 | -0.036 | 0.062 | 0.051 | 0.052 | -0.17, +0.08, +0.09 | -0.22, +0.05, 0.00 |
| 1.0 | fixed point 0.739 | -0.017 | 0.057 | 0.065 | 0.068 | -0.54, +0.40, +0.17 | -0.67, +0.44, +0.20 |
| 1.4 | period 2 | -0.015 | 0.052 | 0.331 | 0.308 | -0.98, +0.97, +0.96 | -0.98, +0.97, +0.94 |
| 1.9 | period 4 | -0.019 | 0.059 | 0.519 | 0.535 | -0.95, +0.91, +0.94 | -0.92, +0.86, +0.90 |
| 2.0 | chaotic, Lyapunov +0.16 | +0.004 | 0.052 | 0.511 | 0.516 | -0.85, +0.73, +0.72 | -0.85, +0.73, +0.72 |
| 2.5 | chaotic, Lyapunov +0.50 | -0.007 | 0.050 | 0.628 | 0.617 | -0.37, -0.25, -0.14 | -0.36, -0.19, -0.08 |
| 2.6 | period 4, Lyapunov -0.11 | +0.002 | 0.054 | 0.618 | 0.635 | -0.27, -0.22, +0.06 | -0.24, -0.23, +0.10 |

The noisy model is the ideal map plus N(0, 0.051) at each step, 200 runs from
the measured first point. Statistics use iterations 101 to 1000.

- **g = 0.5 and 1.0.** The loop sits at the fixed point. The measured means are
  0.867 and 0.726, below the ideal 0.900 and 0.739 by the drift offset of the
  next section.
- **g = 1.4.** Period 2 between about 0.26 and 0.93, as the ideal map gives.
  The orbit changed phase 3 times in 900 iterations. The noisy model does this
  3.8 times on average, with a range of 0 to 11.
- **g = 1.9.** The ideal map has a period-4 orbit at -0.32, 0.02, 0.82, 1.00.
  The measured histogram shows two bands, not four branches. The period-4
  component survives as a correlation: lag 4 is +0.94, above lag 2 at +0.91.
- **g = 2.0.** Two chaotic bands, with the autocorrelation of the noisy model
  to two decimals.
- **g = 2.5 and 2.6.** Both fill the interval from about -0.9 to 1.05. The
  ideal map at 2.6 is in a period-4 window with a negative Lyapunov exponent.
  The measurement does not show the window, and neither does the noisy model.

Where the orbit covers enough of the fringe, the bench map was fitted as
x' = cos(q) + a + b cos(q) - c sin(q) with q = g x. For g = 1.9 to 2.6 the
offset a is within 0.007, the amplitude error b is -0.036 at g = 1.9 and within
0.004 otherwise, and the phase error c is within 0.03 rad.

## Drift budget

| Scan | Minutes | A (DN) | B (DN) | delta (rad) | Visibility |
|---|---|---|---|---|---|
| fA, before g = 0.5 | 0.0 | 24763 | 13686 | 0.070 | 0.553 |
| fA, before g = 1.0 | 16.8 | 24830 | 13560 | 0.183 | 0.546 |
| fA, before g = 1.4 | 33.5 | 24004 | 13230 | 0.134 | 0.551 |
| fA, before g = 1.9 | 50.2 | 23780 | 13117 | 0.153 | 0.552 |
| fA, after | 67.0 | 23069 | 12889 | 0.117 | 0.559 |
| fB, before g = 2.0 | 69.8 | 25084 | 12390 | 0.271 | 0.494 |
| fB, before g = 2.5 | 86.7 | 24974 | 12309 | 0.257 | 0.493 |
| fB, before g = 2.6 | 103.4 | 24901 | 12373 | 0.303 | 0.497 |
| fB, after | 120.2 | 24659 | 12347 | 0.275 | 0.501 |

Standard errors per scan: about 50 DN on A, 70 DN on B, 0.005 rad on delta.

- **fA.** A fell 6.8 % and B fell 5.8 % over 67 minutes, steadily, with the
  visibility unchanged. That is a loss of light on the ROI, not of contrast.
  delta moved between 0.07 and 0.18 rad from scan to scan, many times its
  standard error, with no trend.
- **fB.** A fell 1.7 %, B 0.4 %, and delta stayed within 0.05 rad.
- **Between the runs.** The step in A, B and delta is not drift. `fB` used the
  ROI of preview `p2`, one row away from the ROI of `fA`.

The table below compares each loop with its two scans. "Expected" is the mean
residual over the visited orbit if A, B and delta moved linearly from the scan
before to the scan after.

| g | Expected mean r | Measured mean r | Expected second half minus first half | Measured |
|---|---|---|---|---|
| 0.5 | -0.026 | -0.036 | -0.025 | -0.022 |
| 1.0 | -0.023 | -0.017 | -0.024 | -0.019 |
| 1.4 | -0.017 | -0.015 | -0.018 | +0.001 |
| 1.9 | -0.024 | -0.019 | -0.023 | -0.025 |
| 2.0 | -0.003 | +0.004 | -0.003 | -0.006 |
| 2.5 | -0.003 | -0.007 | -0.004 | -0.003 |
| 2.6 | -0.010 | +0.002 | -0.009 | -0.007 |

The two scans predict the offset of every loop to within 0.012 in x. The bias
of the `fA` loops, about -0.02, is therefore drift between scans and not a
defect of the map. Scanning before every gain kept it at that level.

## Noise budget

| Source | Size in x | How it was found |
|---|---|---|
| One frame in the loop | 0.051 (0.046 to 0.055 by gain) | residual after the fitted bench map |
| One frame in a phase scan | 0.035 to 0.046 | scatter of the 3 repeats per phase |
| Drift between scans | up to 0.036 as an offset | previous section |
| SLM phase step, 2 pi / 196 | at most 0.009 | rounding of 0.032 rad steps |
| Memory of the previous pattern | 0.000 +/- 0.002 of the step | regression on the previous target |

- The residual is Gaussian (first figure, last panel).
- The loop noise is somewhat above the scan repeat noise. The repeats are taken
  within two seconds on an unchanged pattern, so they miss the slow part.
  Means of 50 residuals scatter 1.1 to 2.1 times more than white noise would,
  and the lag-1 autocorrelation of the residual is at most +0.18.
- The noise depends on the position on the fringe. A three-term fit gives a
  constant part of 0.032, a phase jitter of 0.031 rad and a relative intensity
  noise of 1.3 %. The fit is rough: the measured curve is not symmetric about
  the fringe minimum, so these three numbers are orders of magnitude only.
- The settling time is enough. A pattern that had not settled, or a stale
  frame, would pull x_n+1 toward the previous target. The fitted pull is
  below 0.001 at all four gains from 1.9 to 2.6.

## EDMD on the measured series

Settings as in `run_edmd_study`: Chebyshev dictionary of degree 12, ridge
1e-10. Each model is fitted to the first 699 pairs of one loop and tested on
starts 701 to 980, against the measured x_n+h. Degree 4 and linear DMD are
shown for comparison.

| g | h = 1: EDMD measured | h = 1: ideal map | h = 1: linear DMD | h = 10: EDMD measured | h = 10: ideal map | Spread of the data |
|---|---|---|---|---|---|---|
| 0.5 | 0.054 | 0.069 | 0.054 | 0.053 | 0.065 | 0.053 |
| 1.0 | 0.060 | 0.062 | 0.057 | 0.067 | 0.068 | 0.067 |
| 1.4 | 0.051 | 0.051 | 0.067 | 0.132 | 0.131 | 0.304 |
| 1.9 | 0.062 | 0.073 | 0.150 | 0.121 | 0.188 | 0.498 |
| 2.0 | 0.053 | 0.052 | 0.245 | 0.308 | 0.336 | 0.510 |
| 2.5 | 0.048 | 0.054 | 0.592 | 0.634 | 0.868 | 0.633 |
| 2.6 | 0.052 | 0.057 | 0.592 | 0.612 | 0.913 | 0.612 |

- **One step.** The model learned from the data predicts at the noise floor,
  0.048 to 0.062. It matches or beats the ideal map, because it also learns
  the drift offset (g = 0.5: 0.054 against 0.069).
- **Many steps.** In the chaotic loops the EDMD forecast relaxes to the mean,
  and its error saturates at the spread of the data. Iterating the ideal map
  keeps full amplitude with the wrong phase, and its error goes to about 1.4
  times the spread.
- **Linear DMD** is as good as EDMD at the fixed points and fails from g = 1.9
  upward.
- **Degree.** Degree 4 is enough for one step at every gain. Degree 12 does not
  overfit with 699 pairs, apart from a slight loss at g = 1.0.

Leading eigenvalues other than 1:

| g | Measured, degree 12 | Measured, degree 4 | Ideal-map data, degree 12 | Expected without noise |
|---|---|---|---|---|
| 0.5 | +0.32, -0.23 | -0.21 | -0.218 | multiplier -0.218 |
| 1.0 | -0.58 | -0.58 | -0.674 | multiplier -0.674 |
| 1.4 | -0.998 | -0.997 | -0.999 | -1 |
| 1.9 | -0.998, 0.00 +/- 0.75i | -0.993, 0.01 +/- 0.72i | -1, +/- 1.00i | -1, +/- i |
| 2.0 | -0.95, -0.16 +/- 0.58i | -0.94, 0.04 +/- 0.62i | -1.00, +/- 0.96i | none isolated |
| 2.5 | -0.40 +/- 0.60i | -0.30 +/- 0.63i | -0.50 +/- 0.53i | none isolated |
| 2.6 | -0.11 +/- 0.61i | -0.10 +/- 0.56i | -0.01 +/- 0.96i, -0.95 | -1, +/- i |

- At g = 0.5 the measured eigenvalue -0.21 to -0.23 is the multiplier of the
  fixed point, -0.218. The +0.32 of the degree-12 fit has no counterpart at
  degree 4 or in linear DMD and is a fit to noise.
- At g = 1.0 the measured value, -0.58, is 14 % smaller in magnitude than the
  multiplier. Removing the slow drift from the series moves the lag-1
  autocorrelation only from -0.54 to -0.56, so drift does not explain it. This
  is open.
- At g = 1.4 the period-2 eigenvalue -1 is recovered to 0.002.
- At g = 1.9 the pair that marks period 4 is at modulus 0.75 instead of 1. At
  g = 2.6 no eigenvalue is near a fourth root of unity at all.

Because the loop feeds back the measured x_n, the series is a Markov chain,
and EDMD estimates the Koopman operator of the noisy map. A modulus below 1
measures how fast the noise destroys the phase of the cycle. It is a property
of the bench, not an error of the fit.

## Limits

- One loop per gain. The comparison with the noisy model uses 200 simulated
  runs but a single measured one.
- The full raw frames stayed on the lab PC. This analysis uses the ROI sums and
  the logged window maxima only.
- The camera gain in electrons per DN is not known here, so the share of shot
  noise could not be computed.
- The eigenvalues carry no error bars.
- The script ran on MATLAB R2026b.

## For a further run

A further bench run needs a new lab request. Three changes
would answer what this run leaves open:

- average several frames per iteration; four frames would halve the noise and
  should separate the four branches at g = 1.9 and show whether the window at
  g = 2.6 returns;
- let the bench warm up, or log the laser power, to find the cause of the 6 %
  fall in `fA`;
- add gains on both sides of the first flip at g = 1.319.
