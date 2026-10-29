# Numerical findings from the simulation

Executed with MATLAB R2026a, default configuration and seed 451. These are simulated results, not observations from the laboratory. All 38 MATLAB unit tests pass.

## Ideal map

For b=0, 3,000 transient updates and 4,096 saved samples:

| Gain g | Detected orbit | Largest Lyapunov exponent per iteration |
|---:|---|---:|
| 0.5 | Fixed point | -1.5252556 |
| 1.0 | Fixed point | -0.3951010 |
| 1.4 | Period two | -0.1999181 |
| 1.9 | Period four | -0.3788123 |
| 2.0 | Aperiodic over the period test, positive LE | +0.1559368 |
| 2.5 | Aperiodic over the period test, positive LE | +0.4937711 |
| 2.6 | Period four window | -0.1112572 |

The positive fixed point satisfies x=cos(g*x). At the first flip, -g*sin(g*x)=-1. With q=g*x, eliminating g gives q*tan(q)=1 for q in (0,pi/2), then g=q/cos(q). A bracketed `fzero` solve gives **g=1.3191565049**, independently verifying the supplied reference value.

The gain sweep covers [0,4] at spacing 0.002 with three initial conditions. The detected window table contains candidate intervals per seed, including the main cascade; `chaosOnBothSides` marks intervals bracketed by positive finite-time exponents. Do not treat their number as a count of distinct mathematical windows. Finite sampling, slow convergence near bifurcations, and the maximum tested period limit classification. A differing-period flag is only a prompt for a more detailed basin study, not a proof of multistability.

## Fourier response

With the illustrative default 3-by-3 ROI, visibility B/A is **0.304970**, B is approximately **470.614** in arbitrary integrated intensity units, and the sinusoidal fit RMSE is about **4.22e-13**. The largest relative unitary-FFT power error in the scan is **4.28e-15**. The calibrated optical map differs from the ideal cosine map by at most **2.16e-15**; the full feedback loop's one-step residual is **2.66e-15**.

Two fixed coherent regional fields with one uniform relative phase produce a sinusoid algebraically, even with a static spatial wavefront. Changing the ROI, field balance, static incoherent background or coherence changes A, B and delta. Exact recalibration therefore restores the cosine map whenever contrast remains nonzero. This does not mean the geometry is unimportant: the normalized read-noise sensitivity is sqrt(N_ROI)/B.

| Scenario | Visibility | Normalized sigma for unit independent pixel read noise |
|---|---:|---:|
| Default 3-by-3 ROI | 0.30497 | 0.006375 |
| Point ROI | 0.99954 | 0.001717 |
| 5-by-5 ROI | 0.14210 | 0.019908 |
| 11-by-11 ROI | 0.05517 | 0.10418 |
| Region-two amplitude ratio 0.4 | 0.21464 | 0.015937 |
| Uniform background 20/bin | 0.27311 | 0.006375 |
| Mutual coherence 0.4 | 0.12199 | 0.015937 |

Uniform background reduces visibility without changing B and therefore does not increase additive read-noise sensitivity in this model. It would increase photon noise and use camera dynamic range. Larger ROIs can cancel the interfering cross term; full-plane collection eliminates it by power conservation.

## EDMD results and limits

The default degree-12 Chebyshev dictionary, ridge 1e-10, and 24 training trajectories of 80 pairs produce full rank 13 with condition numbers about 57–151. Training includes transients. Nineteen different initial conditions form validation trajectories; their samples do not enter fitting. Attractor-only training has ranks 1, 2 and 4 for fixed, period-two and period-four regimes, and its nonzero periodic eigenvalues agree with the expected roots of unity to approximately 1e-10 or better.

| Gain | One-step RMSE | 10-step RMSE | 60-step RMSE |
|---:|---:|---:|---:|
| 0.5 | 7.63e-9 | 1.28e-11 | 1.28e-11 |
| 1.4 | 4.56e-9 | 0.00338 | 0.0974 |
| 1.9 | 4.50e-9 | 0.201 | 0.150 |
| 2.0 | 2.08e-9 | 0.351 | 0.319 |

These results demonstrate both useful local approximation and the limitations of a small dictionary propagated linearly. Repeated multiplication by K can accumulate closure error and amplify weak spectral errors even on a stable periodic attractor. The transient-enriched fit need not preserve an exactly neutral periodic eigenvalue. Relifting an estimated x every step would be a different nonlinear predictor and is not used to improve these reported scores. Polynomial conditioning and regularization sensitivity are shown in the study outputs. The linear DMD baseline uses x alone, without a constant, and cannot represent the cosine map's offset.

Chaotic predictions lose trajectory detail with horizon; finite EDMD eigenvalues depend on dictionary, data distribution, truncation and ridge. No claim is made that all plotted eigenvalues are true isolated Koopman eigenvalues of the chaotic system.

## Virtual experiment

The full FFT loop uses the same display/capture sequence intended for later hardware. At g=2 the 1,000-step ideal loop gives an exponent about **0.14967** after discarding 200 points; its difference from the longer scalar estimate reflects finite trajectory length. Additive camera read noise targets normalized sigma=0.01 and yields an observed value **0.01026**. The noisy state is fed back, so it changes future phase commands, rather than only corrupting a stored trace. Separate noiseless expected measurements are saved for diagnosis.

The noise gain sweep uses a reduced calibrated stochastic map. Its common-noise conditional exponent measures sensitivity under the same noise realization; it does not establish deterministic chaos in noisy data. Quantization, settling memory, saturation and drift can invalidate the one-dimensional deterministic model. Those configurable effects are available for focused follow-up studies; they are not all enabled together in the baseline comparison.

The optical sampling, detector gain and phase response are illustrative. Actual camera pixels, aberrations, coherent zero-order contamination, settling behavior, timing, phase LUT and noise statistics need measurement before comparison to laboratory data. The multiregion extension remains optional future work.
