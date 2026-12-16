# Lab run 2: replicas, seeds and a gain sweep

Run `phys451-trajectories-2`, 8 December 2026. Code: `scripts/run_lab_trajectories.m`.
Analysis: `scripts/run_lab_analysis_2.m`, which writes everything in `results/lab_run_2/`.
All numbers below are in `results/lab_run_2/lab2_analysis_summary.txt`.

## What was measured

| run | what | size |
| --- | --- | --- |
| `rA` | replicas: 8 starts, each repeated 10 times, 10 steps | g = 0.5, 1.4, 2.5 |
| `eA` | seeds: 24 different starts, 40 steps | g = 1.0, 2.0 |
| `wA` | sweep: one trajectory of 120 steps per gain | 30 gains, 1.00 to 1.87 |
| `wB` | sweep: the same | 31 gains, 1.90 to 2.80 |

11 640 loop steps in all, 0.885 s per step, no frame discarded, every phase scan passed.
The model throughout is x(n+1) = cos(g x(n)) + noise, with b = 0.

## Findings

1. **The response is the ideal cosine.** Fitting a + c cos(q) - s sin(q) to all 11 640
   steps gives c = 0.9998 +- 0.0010, s = -0.0023 +- 0.0009, a = 0.0095 +- 0.0008.
   The noise of one step is 0.057 rms (0.051 in run 1).
2. **Nearby states part as the noisy map says.** At g = 2.5 the spread between repeats
   grows 0.043, 0.086, 0.163, 0.306, 0.432 and saturates near 0.6 after five steps.
   All 10 steps lie inside the 95 % band of the ideal map with the measured noise.
   At g = 0.5 the spread stays at the noise (0.05); at g = 1.4 it rises slowly to 0.11.
3. **The measured bifurcation diagram follows the noisy map.** Over 61 gains the size of
   the attractor lies inside the 95 % band at 50 gains and the step-to-step correlation
   at 54. Noise blurs the period doubling at g = 1.319 into a gradual widening and hides
   the periodic windows of the ideal map.
4. **The noise is not white.** About 9 % of its variance is a slow part (rms 0.017) with a
   correlation time near 100 s. This is new; run 1 could not separate it.
5. **The fixed-point multiplier at g = 1 is consistent with the ideal one once the slow
   part is allowed for.** An estimator that is immune to a slow baseline gives
   -0.650 +- 0.032 against the ideal -0.674. Plain straight-line fits give -0.60, as in
   run 1 (-0.58); the slow noise explains part of that gap, not all of it (see below).
6. **EDMD trained on some trajectories predicts the others as well as the ideal map.**
   One step ahead its error is the noise of one step at all three gains.

## 1. Response and noise

![response](../results/lab_run_2/lab2_response.png)

Every step gives one pair: the phase put on the SLM and the x measured next. Top left
shows all of them on the cosine. Per run the amplitude is 0.998 (`rA`), 0.987 (`eA`),
0.999 (`wA`), 1.001 (`wB`); `eA` covers the narrowest range of phase.

Top right: the noise depends on the phase. It is about 0.02 where the ROI is dark
(q near -pi) and 0.05 to 0.07 elsewhere. That is what noise proportional to the light
level would do; a phase-noise part may add to it on the slopes. Not separated here.

The mean residual per gain file moves between -0.03 and +0.04 (sd 0.016): the baseline
wanders between phase scans. Within the long trajectories (g >= 1.4, 5546 steps) the
residual is correlated with later residuals:

| lag (steps) | 1 | 2 | 4 | 8 | 16 | 32 | 48 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| correlation | 0.121 | 0.098 | 0.093 | 0.090 | 0.048 | 0.104 | 0.055 |

Standard error 0.013 to 0.017. A fit f exp(-k/tau) gives f = 0.092 and tau = 118 steps
(104 s); tau is poorly fixed because a trajectory is only 120 steps long.

The interferometer phase delta moved from -0.16 rad (`rA`, `eA`) to 0.08-0.15 (`wA`)
and 0.70 (`wB`); the first jump comes with the new preview and ROI, the second happened
in the hour between the sweeps. Within one run delta stayed within 0.08 rad.

## 2. Replicas: how fast nearby states part

![replicas](../results/lab_run_2/lab2_replicas.png)

Spread = standard deviation over the 10 repeats of one start, then the geometric mean
over the 8 starts. Blue: the same design simulated 2000 times with the ideal map and the
noise of that gain file. Grey dashes: the measured first values carried by the ideal map
with no further noise.

| g | measured spread, steps 0 to 5 | steps inside the band |
| --- | --- | --- |
| 0.5 | 0.048 0.044 0.048 0.052 0.056 0.052 | 9 of 10 |
| 1.4 | 0.054 0.060 0.070 0.069 0.098 0.089 | 8 of 10 |
| 2.5 | 0.043 0.086 0.163 0.306 0.432 0.592 | 10 of 10 |

At g = 2.5, with the noise of one step taken out, the spread is stretched by 1.60, 1.81
and 1.85 in the first three steps (geometric mean 1.75). The ideal map gives 1.58 along
the same starts and 1.64 per step on the attractor (Lyapunov exponent +0.50). With only
10 repeats a single spread is uncertain by about 25 %, so these agree.

At g = 1.4 the ideal map contracts (grey line falls), yet the measured spread grows:
the noise kicks the repeats onto different phases of the period-2 orbit. The measured
points sit at the lower edge of the band (two steps just below it).

The two lower left panels show the 10 repeats of one start at g = 2.5: together for two
or three steps, unrelated after five. A prediction from a known start is useful for
about three steps at this noise.

## 3. Fixed point at g = 1

![fixed point](../results/lab_run_2/lab2_fixed_point.png)

The 24 starts fall onto the fixed point within three steps; measured 0.742, ideal 0.739.
The multiplier is the slope of x(n+1) against x(n) there, ideal -0.674.

| estimator | measured | ideal map, white noise | ideal map, white + slow noise |
| --- | --- | --- | --- |
| straight line | -0.599 +- 0.029 | -0.665 +- 0.023 | -0.642 +- 0.027 |
| line, each trajectory about its mean | -0.613 +- 0.030 | -0.671 +- 0.023 | -0.669 +- 0.024 |
| fitted cosine | -0.605 +- 0.023 | -0.672 +- 0.020 | -0.657 +- 0.021 |
| lags 0, 1, 2 | -0.650 +- 0.032 | -0.667 +- 0.028 | -0.667 +- 0.029 |

The last two columns are the same estimator on 1000 simulated copies of the run.
"lags 0, 1, 2" is (c2 - c1)/(c1 - c0) with c_k the covariance at lag k; a baseline that
moves slowly adds the same amount to every c_k and cancels.

Reading: the plain fits are 2.5 to 3.4 sd flatter than white noise allows, and still 1.6
to 2.4 sd flatter with the slow part of section 1 put in. The estimator built to ignore a
slow baseline agrees with the ideal value (0.6 sd). The seven sweep trajectories below
g = 1.2 say the same: line fit +0.042 above the ideal multiplier where +0.024 is expected,
lags 0, 1, 2 +0.003 (sd of the mean 0.025 to 0.028).

Two other causes were tested and ruled out with the data away from the fixed point:
memory of the step before (coefficient on cos(q(n-1)): -0.003 +- 0.005 in `wB` and `rA`)
and a locally flatter response near q = 0.74 (slope of the residual there
+0.002 +- 0.006 over 3420 steps).

Not settled: whether the remaining 0.02 to 0.05 in the plain fits is chance or a slow
part larger than the one fitted in section 1.

## 4. Gain sweep

![bifurcation](../results/lab_run_2/lab2_bifurcation.png)

Top: steps 40 to 119 of every trajectory, measured, simulated with the measured noise,
and ideal. The red line marks g = 1.319, where the ideal fixed point loses stability.

Bottom left, size of the attractor: the measured standard deviation starts to rise near
g = 1.2, before the ideal bifurcation, as the noisy map does. Inside the 95 % band at
50 of 61 gains (58 expected if the model were exact); the misses are scattered from
g = 1.12 to 2.32; five lie between 1.6 and 1.9, each by about 0.03 or less.

Bottom centre, correlation of x(n) with x(n+1): below g = 1.3 it follows the ideal
multiplier towards -1, stays near -0.98 through the period-2 range, and returns to zero
by g = 2.8. Inside the band at 54 of 61 gains.

The ideal map has periodic windows between g = 2.0 and 2.4 (bottom right, where the
Lyapunov exponent dips below zero). None is visible in the measurement or in the noisy
simulation: with noise 0.055 the windows are filled in.

## 5. EDMD across trajectories

![edmd](../results/lab_run_2/lab2_edmd.png)

Trained on two trajectories in three, tested on the third. Chebyshev dictionary, ridge
1e-10, x divided by 1.2 so that measured values above 1 stay inside the dictionary's
range (run 1 did not rescale).

| data | steps ahead | degree 12 | degree 4 | linear DMD | ideal map | noise |
| --- | --- | --- | --- | --- | --- | --- |
| `eA` g = 1.0 | 1 | 0.049 | 0.049 | 0.065 | 0.050 | 0.056 |
| `eA` g = 2.0 | 1 / 3 / 5 | 0.051 / 0.140 / 0.284 | 0.052 / 0.249 / 0.317 | 0.284 / 0.374 / 0.418 | 0.059 / 0.155 / 0.282 | 0.053 |
| `rA` g = 2.5 | 1 / 2 / 3 | 0.060 / 0.130 / 0.255 | 0.060 / 0.235 / 0.582 | 0.531 / 0.614 / 0.628 | 0.058 / 0.128 / 0.240 | 0.051 |

Degree 12 matches the ideal map at every horizon where either is useful. At g = 2.5 the
forecast is at the level of the spread of the data (0.61) after four steps, as section 2
says it must be. Past that point the EDMD forecast settles at the mean while the ideal
map keeps a definite, wrong value, so EDMD has the smaller error.

At g = 1.0 the leading eigenvalue is -0.60 (degree 12) or -0.61 (degree 4), the same
flattened value as the line fits of section 3, for the same reason. The next one, 0.47 at
degree 4, is close to the square of the ideal multiplier, 0.454.

## Not verified

- The slow part of the noise is described by one exponential; its cause (laser power,
  air currents, the SLM) was not identified.
- The dependence of the noise on the light level is read off one plot, not fitted.
- Period 4 near g = 1.9 and the windows above g = 2 cannot be confirmed at this noise.
- The analysis script was run on MATLAB R2026b only.
