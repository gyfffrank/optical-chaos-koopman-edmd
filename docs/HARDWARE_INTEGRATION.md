# Future hardware integration

**Update, December 2026.** Adapters for the laboratory bench now exist: `hardware/openLabBench.m` and `hardware/createLabCallbacks.m` implement the two callbacks on top of the PHYS-410 repository's `+optics` and `+camera` functions, and `lab451` runs the live steps. They are tested against a mock bench only; no live run has been made. See [the lab runbook](LAB_RUNBOOK.md). The rest of this page describes the interface they implement.

The current deliverable is a working simulation. No vendor SDK is assumed or called. Exact device models, pixel sizes, phase LUT and camera API must come from the actual setup. `cfg.hardware.enableLive=false` is the default.

## The two functions to connect

1. `callbacks.display(phaseMatrix)` takes a matrix in radians. Wrap the laboratory's Hamamatsu phase-pattern display function here. Apply the measured phase-to-grayscale LUT at 632 nm, select the actual active region, respect orientation, and use the real display/SDK path. The simulated 96-by-128 grid must be replaced by actual SLM dimensions before live use.
2. `[frame,info] = callbacks.capture()` wraps the existing MATLAB Thorlabs camera-acquisition code. Return a finite 2-D numeric frame and metadata: `frameId`, `timestamp` in UTC POSIX seconds, `stale`, and `saturated`. Derive freshness from camera sequence numbers/timestamps or a validated trigger scheme; host call count alone does not demonstrate freshness. Detect saturation from raw pixels before background subtraction or ROI summation. Apply the chosen background/gain correction consistently during calibration and feedback.

`hardware/displayPhasePattern.m` and `hardware/captureCameraFrame.m` define these boundaries and error when no callback is supplied. `createHardwareAdapter` wraps both callbacks and a user-specified static safe pattern. Its reset calls the display callback; any device-specific stop, queue flush and settling operations belong in that callback. No connection is opened merely by adding the project to the MATLAB path.

## Required calibration metadata

Start from `hardwareCalibrationTemplate()`. Populate actual SLM pixel dimensions, valid active region, wavelength-specific phase LUT, camera background/gain, finite camera ROI mask, raw saturation threshold, settling time, frames to discard and acquisition parameters. Store these together with fitted A, B, delta, pass/fail diagnostics, and acquisition date in a MAT file. Do not load virtual calibration as hardware calibration.

For real hardware, SLM and camera array sizes can differ. `cfg.optics.gridSize`, common phase mask and beam geometry determine the SLM pattern size; `scan.roiMask` is the independent camera-sized mask. This first simulator uses FFT camera sampling and does not calibrate actual camera-to-SLM geometry for you.

## Calibration and feedback sequence after adapters exist

The following is an interface template, not an executable vendor example. Replace the named placeholders with the laboratory's actual functions and measured metadata first:

```matlab
cfg = setupProject();
% Set cfg.optics.gridSize and phase geometry to the actual SLM.
% metadata = measured laboratory metadata; safePattern = chosen static pattern.
% callbacks.display = @(phase) YOUR_PHASE_DISPLAY_ADAPTER(phase, metadata);
% callbacks.capture = @YOUR_CAMERA_ADAPTER;

% Explicit live opt-in occurs only after those adapters are implemented:
% cfg.hardware.enableLive = true;
% io = createHardwareAdapter(callbacks, safePattern, cfg.hardware.enableLive);
% options = cfg.virtual;
% options.enableLive = true;
% options.settlingTime = metadata.settlingTime;
% options.discardFrames = metadata.discardFrames;
% scan = cfg.calibration;
% scan.roiMask = metadata.cameraROIMask;
% calibration = runCalibration(io, cfg.optics, options, scan);
% calibration.metadata = metadata;
% save('measured_calibration.mat','calibration');
% assert(calibration.passed, strjoin(calibration.failureReasons, '; '));
% log = runFeedbackLoop(io, cfg.optics, calibration, options);
% save('measured_feedback.mat','log');
```

`runCalibration` displays a full phase scan, waits, discards configured buffers, acquires repeated fresh frames, averages ROI signals, and fits the fringe. Insufficient contrast, excessive residuals or any reported saturation make calibration fail. `runFeedbackLoop` refuses failed calibration and requires explicit live opt-in. Each loop displays the delta-corrected phase, settles, captures a fresh frame, checks saturation, normalizes the ROI, computes the next q, and logs data. Stale frames are retried at most eight times. They are not silently fed back.

The loop uses `onCleanup` to restore the safe pattern on normal completion, a stop callback or an error. Set `options.stopRequested` to a zero-argument function returning true when a stop is requested. MATLAB interruption normally invokes cleanup; a process/device failure cannot guarantee an SLM reset. Device-level behavior must be tested with the actual acquisition stack. An error stops the call before its output log is returned; for long laboratory runs, add incremental disk logging to the hardware adapter before deployment.

`scripts/run_hardware_experiment.m` is a convenience entry point requiring explicit opt-in, both callbacks and a measured calibration. It was not tested against physical hardware. The virtual interfaces and their sequencing/error handling were tested with synthetic frames and mocks.
