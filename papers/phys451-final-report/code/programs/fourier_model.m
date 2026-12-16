function result = fourier_model()
%FOURIER_MODEL Fourier-optics model of the two-region SLM, the lens and a finite camera ROI.
% Writes fourier_model.mat (Figure 3 and the numbers of Section 4.2).
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'helpers'));

% Illustrative grid, sample pitch and beam waist; wavelength and focal length of the bench
gridSize = [96 128]; pitch = 12.5e-6; waist = 0.45e-3; wavelength = 632.8e-9; focalLength = 0.50;
[amplitude,secondHalf] = twoRegionBeam(gridSize,pitch,waist);
center = floor(gridSize/2)+1;                         % focal-plane sample of the optical axis
fprintf('focal-plane sample spacing: %.0f um (x), %.0f um (y)\n', ...
    1e6*wavelength*focalLength./(gridSize([2 1])*pitch));

% Signal of a square ROI of half-width h for a list of phase steps
frame = @(theta) focalPlaneIntensity(amplitude.*exp(1i*theta*secondHalf));
roiSum = @(I,h) sum(I(center(1)-h:center(1)+h,center(2)-h:center(2)+h),'all');
scan = @(thetas,h) arrayfun(@(theta) roiSum(frame(theta),h),thetas);

% Phase scan with the 3-by-3 ROI and the fringe fit
theta = linspace(0,2*pi,65).';
signal = scan(theta,1);
fit = fitFringe(theta,signal);
fprintf('3-by-3 ROI: visibility %.4f, fit rms residual %.2g, condition number %.2f\n', ...
    fit.visibility,fit.rmse,fit.conditionNumber);

% Frames at three phases, and the power-conservation test of the transform
phases = [0 pi/2 pi]; frames = zeros([gridSize 3]); powerError = zeros(1,3);
for k = 1:3
    frames(:,:,k) = frame(phases(k));
    powerError(k) = abs(sum(frames(:,:,k),'all')/sum(amplitude(:).^2)-1);
end
fprintf('largest relative power error of the transform: %.2g\n',max(powerError));

% The map realised by the calibrated optics against the ideal cosine, at g = 2
x = linspace(-1,1,301).'; g = 2;
opticalMap = (scan(mod(g*x-fit.delta,2*pi),1)-fit.A)/fit.B;
mapError = max(abs(opticalMap-cos(g*x)));
fprintf('largest difference between the optical map and cos(g x): %.2g\n',mapError);

% ROI size against visibility and read-noise sensitivity sqrt(N_ROI)/B
halfWidths = [0 1 2 5]; roiTable = zeros(numel(halfWidths),3);
for k = 1:numel(halfWidths)
    f = fitFringe(theta,scan(theta,halfWidths(k)));
    roiTable(k,:) = [(2*halfWidths(k)+1)^2 f.visibility (2*halfWidths(k)+1)/f.B];
    fprintf('ROI of %3d samples: visibility %.4f, noise sensitivity %.4g\n',roiTable(k,:));
end

roiMask = false(gridSize); roiMask(center(1)-1:center(1)+1,center(2)-1:center(2)+1) = true;
result = struct('theta',theta,'signal',signal,'fit',fit,'phases',phases,'frames',frames, ...
    'roiMask',roiMask,'powerError',powerError,'mapError',mapError,'roiTable',roiTable);
save(fullfile(root,'fourier_model.mat'),'result');
end
