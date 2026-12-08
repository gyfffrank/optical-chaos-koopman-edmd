function optics = labOptics(optics, slmCfg, bench)
%LABOPTICS Replace the simulated SLM grid with the real panel geometry.
% slmCfg is the PHYS-410 slm_config struct. The camera is not modelled here:
% the camera ROI is a separate, camera-sized mask (scan.roiMask).
optics.gridSize = [slmCfg.slmResV slmCfg.slmResH];
optics.pixelPitch = [slmCfg.slmPixelSize slmCfg.slmPixelSize];
optics.wavelength = slmCfg.lambda;
optics.regionSplitOffset = bench.splitOffset_px;
optics.staticWavefront = [];
optics.roiMask = []; optics.roiCenter = []; % simulated FFT-grid ROI is not used live
if bench.useLabGrating
    % optics.grating uses phase = 2*pi*(nx*x/W + ny*y/H) with y pointing up
    % (row index decreasing); this project uses [y x] cycles with y = row index.
    optics.gratingCycles = [-slmCfg.grating.ny, slmCfg.grating.nx];
else
    optics.gratingCycles = [0 0];
end
end
