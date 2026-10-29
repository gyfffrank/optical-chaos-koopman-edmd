function [frame, info] = simulateFourierCamera(phaseMatrix, optics, model)
%SIMULATEFOURIERCAMERA Two-region Fourier optics with a unitary discrete FFT.
% frame is optical power per Fourier sample in arbitrary units. Multiplying
% E_slm by exp(i*phi) preserves sum(frame(:)) when background is zero.
% To express power per focal-plane area, divide frame by dxFocal*dyFocal.
% The geometric lambda*f coordinates do not imply an actual camera pixel size.
% phaseMatrix already includes any common grating/static-wavefront mask.
% For speed, pass prepareFourierModel(optics) as the optional third argument.
if nargin < 2, optics = defaultOpticsConfig(); end
if nargin < 3, model = prepareFourierModel(optics); end
validateattributes(phaseMatrix,{'numeric'}, ...
    {'real','finite','size',model.gridSize});
validateattributes(optics.visibility,{'numeric'},{'scalar','real','>=',0,'<=',1});
validateattributes(optics.background,{'numeric'},{'scalar','real','nonnegative','finite'});
field = model.amplitude .* exp(1i*phaseMatrix);
normalization = sqrt(numel(field));
if optics.visibility == 1
    farField = fftshift(fft2(ifftshift(field)))/normalization;
    intensity = abs(farField).^2;
else
    % Reduced mutual coherence: diagonal powers plus a scaled cross term.
    % This is an ensemble-averaged intensity model, not photon noise.
    field1 = field; field1(model.mask2) = 0;
    field2 = field; field2(~model.mask2) = 0;
    far1 = fftshift(fft2(ifftshift(field1)))/normalization;
    far2 = fftshift(fft2(ifftshift(field2)))/normalization;
    intensity = abs(far1).^2 + abs(far2).^2 + ...
        2*optics.visibility*real(far1.*conj(far2));
    intensity = max(intensity,0); % remove roundoff at destructive interference
end
frame = intensity + optics.background;
info.signal = sum(frame(model.roiMask));
info.roiMask = model.roiMask;
info.xFocal = model.xFocal;
info.yFocal = model.yFocal;
info.totalInputPower = model.totalInputPower;
info.totalCoherentPower = sum(intensity(:));
info.totalCameraPower = sum(frame(:));
info.powerRelativeError = abs(info.totalCoherentPower-info.totalInputPower) / ...
    max(info.totalInputPower,realmin);
end
