function displayPhasePattern(phaseMatrix, displayCallback)
%DISPLAYPHASEPATTERN Adapter boundary: phaseMatrix is radians, not grayscale.
% Supply a callback that applies the measured wavelength-specific LUT, maps
% the valid active area, and uses your actual Hamamatsu display implementation.
if nargin < 2 || ~isa(displayCallback,'function_handle')
    error('OpticalChaos:MissingAdapter','Supply your phase-to-device display callback.');
end
validateattributes(phaseMatrix,{'numeric'},{'2d','real','finite'});
displayCallback(mod(phaseMatrix,2*pi));
end
