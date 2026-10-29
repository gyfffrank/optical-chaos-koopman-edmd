function optics = defaultOpticsConfig()
%DEFAULTOPTICSCONFIG Illustrative optics, not specifications of laboratory devices.
% Sizes and pitches are ordered [rows,columns] and [dy,dx], respectively.
optics.gridSize = [96 128];
optics.pixelPitch = [12.5e-6 12.5e-6]; % m, illustrative simulated pixels
optics.wavelength = 632e-9;           % m, laser wavelength from project brief
optics.focalLength = 0.20;            % m, illustrative Fourier lens
optics.beamWaist = 0.45e-3;           % m, Gaussian AMPLITUDE 1/e radius
optics.region2Amplitude = 1;          % relative field amplitude, not intensity
optics.gratingCycles = [0 0];         % [y,x] cycles across the array
optics.staticWavefront = [];          % optional grid of phase errors in radians
optics.visibility = 1;                % mutual coherence factor in [0,1]
optics.background = 0;                % uniform incoherent intensity per FFT bin
optics.roiHalfWidth = [1 1];          % 3-by-3 finite ROI by default
optics.roiCenter = [];                % [row,column], [] follows grating order
optics.roiMask = [];                  % explicit logical ROI overrides rectangle
end
