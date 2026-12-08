function bench = labBenchConfig()
%LABBENCHCONFIG Settings for the lab bench used by the live adapters.
% The SLM and camera are driven through the PHYS-410 repository's functions
% (optics.display, optics.close, camera.init, camera.capture, camera.close,
% slm_config, thorlab_hardware_config); nothing from it is copied here.
% Values marked BENCH must be confirmed on the bench before a live run.
bench.phys410Root = getenv('PHYS410_ROOT'); % folder of the PHYS-410 clone (branch arc-rays)
bench.slmDevice = 'hamamatsu';      % slm_config device: X10468, 800x600 px of 20 um, display 2
bench.wavelength = 632e-9;          % m; selects the phase LUT (modMaxGray). BENCH: 632 or 632.8 nm
bench.exposure_us = [];             % BENCH: required; choose it with run_lab_preview
bench.gain = 0;                     % camera analog gain, as in the PHYS-410 runs
bench.redParity = [2 2];            % red Bayer sites [row column] of the raw buffer (PHYS-410, verified there)
bench.saturationThreshold = 3900;   % DN of 4095; raw samples at or above this count as saturated
bench.fullScaleDN = 4095;           % 12-bit camera
bench.settlingTime = 0.3;           % s between display and exposure. BENCH: PHYS-410 scans use 0.3 s
bench.discardFrames = 0;            % extra frames thrown away after each display
bench.cropRows = [];                % [first last] in red-sample rows; [] = whole frame
bench.cropCols = [];                % [first last] in red-sample columns
bench.cameraBackground = 0;         % DN subtracted from every returned sample (scalar or crop-sized)
bench.activeRegion = [];            % logical SLM-sized mask; phase outside it is set to 0. [] = whole panel
bench.useLabGrating = true;         % add the PHYS-410 blazed grating so the first order reaches the camera
bench.splitOffset_px = 0;           % BENCH: column offset of the region boundary from the panel centre
bench.logFile = '';                 % CSV, one line per captured frame; '' = none
bench.rawDir = '';                  % folder for full raw Bayer frames; '' = none are saved
bench.rawStride = 0;                % save every n-th captured raw frame (0 = none)
end
