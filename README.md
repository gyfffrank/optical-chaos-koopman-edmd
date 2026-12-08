# PHYS 451 course project: optical feedback chaos and Koopman EDMD

This is the simulation stage of the two-region SLM/camera project. It implements the exact scalar map, Fourier propagation, a virtual feedback experiment, and EDMD analysis. Everything in `results/` is simulated. No laboratory connection or experimental result is claimed.

This project is maintained in the public [optical-chaos-koopman-edmd repository](https://github.com/gyfffrank/optical-chaos-koopman-edmd) and included in the PHYS 451 class repository as the `CourseProject` Git submodule. Collaborators can clone this repository independently; access to the class repository is not required.

```text
git clone https://github.com/gyfffrank/optical-chaos-koopman-edmd.git
cd optical-chaos-koopman-edmd
```

The feedback nonlinearity is implemented by a computer controlling phase; no Kerr nonlinearity is assumed:

```text
S_n = A + B cos(theta_n + delta)
x_n = (S_n - A)/B
q_(n+1) = mod(b + g*x_n, 2*pi)
theta_(n+1) = mod(q_(n+1) - delta, 2*pi)
x_(n+1) = cos(b + g*x_n)                 [ideal calibration]
```

## Run everything

Tested with MATLAB R2026a using core MATLAB functions. No optional toolbox or hardware is required. The plotting code uses `tiledlayout` and `exportgraphics` (R2020a or newer recommended; older releases have not been tested).

In MATLAB, set the current folder to this `CourseProject` directory, then run:

```matlab
cfg = setupProject();
testResults = run_tests();
results = run_demo(cfg);
```

From this project repository's root in a terminal with MATLAB on PATH:

```powershell
matlab -batch "cfg=setupProject(); run_tests(); run_demo(cfg);"
```

When using the project inside the class repository, run from the **class repository root** instead:

```powershell
matlab -batch "cd('CourseProject'); cfg=setupProject(); run_tests(); run_demo(cfg);"
```

## Working with the class-repository submodule

To clone the class repository together with this project:

```text
git clone --recurse-submodules https://github.com/gyfffrank/PHYS-451-Computational-Mechanics.git
```

For an existing class-repository clone, run `git submodule update --init --recursive` from its root. The class repository records a particular project commit. Commit and push project changes from inside `CourseProject` first, then commit the updated `CourseProject` pointer in the class repository. When publishing work from a detached submodule checkout, first create or switch to the intended project branch. Collaborators without write access can fork the public project and submit pull requests.

Temporary build files and the instructor-provided assignment handout stay local. Project source, final proposal PDFs, figures, and numerical results are included in the public repository.

`run_demo` regenerates the PNG figures, individual study MAT files, `demo_results.mat`, and `numerical_summary.txt` in `results/`. It overwrites these named outputs. Tests save `test_results.mat`. Studies use fixed seeds; timestamps are actual execution times and will differ between runs. Floating-point chaotic trajectories may eventually differ between platforms, while short-step accuracy and statistical conclusions remain testable.

For a smaller first run:

```matlab
cfg = setupProject();
scalar = run_scalar_demo(cfg);
fourier = run_fourier_simulation(cfg);
virtual = run_virtual_experiment(cfg);
```

## Reproduce each figure

Run `cfg=setupProject()` first. All commands below are functions and accept an optional configuration struct.

| Command | PNG files written under `results/` |
|---|---|
| `run_scalar_demo(cfg)` | `01_cosine_maps`, `02_cobwebs`, `03_return_maps`, `04_initial_condition_sensitivity` |
| `run_bifurcation_study(cfg)` | `05_bifurcation_gain`, `06_lyapunov_gain`, `07_bifurcation_bias` |
| `run_fourier_simulation(cfg)` | `05_slm_phase_mask`, `06_fourier_intensities`, `07_roi_calibration`, `12_optical_robustness` |
| `run_edmd_study(cfg)` | `edmd_spectra`, `edmd_eigenfunctions`, `edmd_predictions`, `edmd_horizon_errors`, `edmd_sensitivity` |
| `run_calibration(cfg)` | `virtual_calibration` |
| `run_virtual_experiment(cfg)` | `virtual_calibration`, `virtual_feedback_comparison`, `virtual_noise_bifurcation` |
| `run_results_walkthrough(cfg)` (after the gain and EDMD studies) | `walkthrough_bifurcation`, `walkthrough_chaos`, `walkthrough_edmd_chaos` |
| `run_camera_preview(cfg)` | `camera_expected_phase_scan`, `camera_expected_feedback_frames` |

Each study saves a corresponding MAT file containing its settings and numerical arrays. The complete run saves 19 distinct PNGs. Figure filenames have descriptive suffixes; overlapping numerical prefixes do not overwrite files.

For a guided results view, run `run_results_walkthrough(cfg)` after `run_demo`. It adds three explanatory figures, `results_walkthrough.mat`, and `edmd_chaos_scores.csv`. This uses the saved EDMD models without retuning. It adds a constant training-mean predictor as a baseline, shows errors over all 19 validation initial conditions, and compares two exact chaotic trajectories whose initial states differ by 1e-8.

`run_camera_preview(cfg)` provides smooth grayscale predictions of the camera's diffraction pattern and consecutive fixed/periodic/chaotic frames. It uses centered 8x zero padding of the same finite SLM aperture with updated Fourier coordinates and unitary normalization, followed by a separate finite-ROI calibration on those finer samples. Zero padding does not specify actual camera pixels or add physical resolution. Images use a common linear scale, coherent illumination and no grating/background. Physical lengths remain illustrative. Assertions check power conservation and phase-offset normalization; numerical preview data are saved as `camera_preview.mat`.

## Configuration and sampling

`config/default_config.m` collects the defaults; `src/defaultOpticsConfig.m` documents the optical geometry. For example:

```matlab
cfg = setupProject();
cfg.scalar.b = 0.2;
cfg.bifurcation.b = 0.2;  % independent study setting
cfg.bifurcation.gainPoints = 4001;
cfg.bifurcation.initialConditions = linspace(-0.95,0.95,7);
cfg.virtual.g = 1.4;
cfg.virtual.iterations = 2000;
cfg.optics.roiHalfWidth = [0 0];   % point ROI, rows then columns
run_bifurcation_study(cfg);
run_virtual_experiment(cfg);
```

`simulateCosineMap(x0,g,b,nTransient,nSamples)` discards exactly `nTransient` updates, then includes the current state as the first of `nSamples` saved states. With zero transient, the first saved state is `x0`. `iterateCosineMap` is the single-step map. `estimateLyapunov` averages `log(abs(-g*sin(b+g*x)))` over the supplied states; callers are responsible for discarding transients. Exact zero derivatives yield `-Inf`, and positive subnormal values are floored before the logarithm.

The default gain study uses 2,001 points from 0 to 4, three independent initial conditions, 3,000 discarded updates, and 2,048 states for each exponent. It retains 256 states for plotting and period detection. The bias study uses 1,201 points from 0 to 2*pi at g=2.5. Periods require agreement of eight full cycles within an absolute tolerance of 1e-8. Window candidates and differing-period flags are finite-resolution diagnostics, not exhaustive basin or bifurcation proofs. `chaosOnBothSides` distinguishes candidate embedded windows from the primary cascade.

## Fourier optics and the virtual experiment

Illustrative defaults are a 96-by-128 simulated SLM grid, 12.5 micrometre sample pitch, 632 nm wavelength, 200 mm focal length, and 0.45 mm Gaussian amplitude waist. They are **not specifications of the laboratory's Hamamatsu SLM or Thorlabs camera**. The amplitude is `exp(-(x^2+y^2)/w^2)`; `region2Amplitude` scales field amplitude in the second half.

The camera grid is the natural FFT focal-plane sampling, not an independent model of actual camera pixels. The unitary transform is

```matlab
F = fftshift(fft2(ifftshift(E))) / sqrt(numel(E));
I = abs(F).^2;
```

Its discrete summed power equals the input summed power. The focal-plane spacings are `lambda*f/(Nx*dx)` and `lambda*f/(Ny*dy)`; coordinates include the correct DC location for odd and even grids. Pixel-integrated signal is in consistent arbitrary units, not calibrated watts or photon counts. A real camera's pixel size, magnification and resampling must be characterized later.

Only the finite ROI is used for feedback. Integrating the entire ideal Fourier plane removes the phase dependence; the code rejects a full-plane feedback ROI. The optional integer-cycle blazed grating shifts the controlled feature. Uncontrolled zero-order light is not a coherent extra field in this model; a uniform incoherent background is available.

`calibrateInterference` fits `[1 cos(theta) sin(theta)]` by least squares, then returns `B=hypot(C,D)` and `delta=atan2(-D,C)`. The fitted offset is subtracted in the phase command. Contrast, residual and saturation checks must pass before the loop runs. `runCalibration` averages repeated camera frames per phase.

`makeVirtualExperiment` supplies `displayPhasePattern` and `captureCameraFrame`. The loop logs commanded phase, q, raw ROI signal, normalized measured state, noise-free expected signal, UTC timestamps, frame IDs, discarded frames, saturation flags, and selected raw images. It resets on normal exit or errors; a `stopRequested` callback can stop a run safely.

Optional settings in `cfg.virtual` include phase quantization (`phaseLevels=256`), phase scale error, static wavefront RMS, read noise, Gaussian shot-noise approximation, offset/gain, saturation, incomplete settling, stale frames, drift and reduced mutual coherence. All are disabled or ideal in defaults. `phaseOffset` is a common piston and has no effect on ideal interference; use phase scale or a region-dependent static wavefront to model a relative phase error. `safePhase` selects the virtual reset pattern; virtual reset assumes complete settling.

The standard noisy comparison changes only read noise to target normalized sigma=0.01 while retaining the exact baseline calibration. It fits EDMD to one run and evaluates on another initial condition and noise seed. The associated dense gain sweep uses the exact **reduced additive-noise map**, not repeated FFT camera captures. The noisy exponent is a **common-noise conditional exponent** of that random map. The scalar derivative formula is not valid for arbitrary quantized, delayed, drifting or saturating systems; those require a tangent model of the enlarged state or another validated estimator. Noise-free optical state in the log is available only in simulation.

## EDMD interpretation

Samples are rows: `PsiY ~= PsiX*K`. Right eigenvectors define eigenfunctions `phi(x)=Psi(x)*v`; forecasts use `Psi(x0)*K^h*decoder`, without relifting the predicted state. SVD avoids normal equations; ridge penalizes the mean squared lift residual plus `lambda*norm(K,'fro')^2`, with the constant-output column constrained exactly. The decoder selects the exact x observable for polynomial/Chebyshev dictionaries. Raw unwrapped phase is not generally reconstructible globally from a trigonometric dictionary.

The study uses disjoint training and validation initial conditions, keeps transients for stable regimes, and never forms pairs across trajectory boundaries. Attractor-only spectra are reported separately: a fixed point has observable rank one; period-two and period-four orbits have rank two and four. Those spectra are compared to roots of unity. Degree, training size and ridge sweeps use fixed held-out data for diagnostic comparisons; any later tuning should use a new final test set. Short-step accuracy does not guarantee long-term trajectory prediction. Chaotic finite-dimensional eigenvalues are not asserted to be isolated eigenvalues of the true Koopman operator. See [EDMD methods](docs/edmd_methods.md).

## Results, structure and next stage

See [numerical findings](docs/NUMERICAL_FINDINGS.md) and the machine-written [numerical summary](results/numerical_summary.txt). The `src/` functions are individually testable; `scripts/` orchestrates reproducible studies; `tests/` contains 57 tests (38 for the simulation, 19 for the lab adapters against a mock bench). The original brief is preserved in `docs/project_brief.txt`.

No live run has been made. [The integration guide](docs/HARDWARE_INTEGRATION.md) describes the two callbacks and required calibration metadata; adapters for the laboratory bench and the plan for a first run are in [the lab runbook](docs/LAB_RUNBOOK.md). Live acquisition is disabled by default. The optional multiple-region extension is deferred until the two-region simulation has been reviewed.

## References

- Williams, M. O., Kevrekidis, I. G., and Rowley, C. W. (2015). *A Data-Driven Approximation of the Koopman Operator: Extending Dynamic Mode Decomposition*. Journal of Nonlinear Science 25, 1307–1346. [DOI: 10.1007/s00332-015-9258-5](https://doi.org/10.1007/s00332-015-9258-5); [author preprint](https://arxiv.org/abs/1408.4408).
- Hagerstrom, A. M., et al. (2012). *Experimental observation of chimeras in coupled-map lattices*. Nature Physics 8, 658–661. [DOI: 10.1038/nphys2372](https://doi.org/10.1038/nphys2372). This provides related experimental coupled-map context, not evidence that our exact two-region apparatus has already been demonstrated.
