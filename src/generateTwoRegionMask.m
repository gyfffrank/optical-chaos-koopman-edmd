function [mask2, commonPhase, amplitude, geometry] = generateTwoRegionMask(optics)
%GENERATETWOREGIONMASK Gaussian beam with reference left and controlled right.
% E_slm = amplitude .* exp(1i*(commonPhase + theta*mask2)).
% Coordinate zero lies at index floor(N/2)+1 for odd and even grid sizes.
if nargin < 1, optics = defaultOpticsConfig(); end
validateattributes(optics.gridSize,{'numeric'},{'vector','numel',2,'integer','>=',3});
validateattributes(optics.pixelPitch,{'numeric'},{'vector','numel',2,'positive','finite'});
validateattributes(optics.beamWaist,{'numeric'},{'scalar','positive','finite'});
validateattributes(optics.region2Amplitude,{'numeric'},{'scalar','nonnegative','finite'});
ny = optics.gridSize(1); nx = optics.gridSize(2);
iy = -floor(ny/2):ceil(ny/2)-1;
ix = -floor(nx/2):ceil(nx/2)-1;
[xx,yy] = meshgrid(ix*optics.pixelPitch(2),iy*optics.pixelPitch(1));
mask2 = xx >= 0;
amplitude = exp(-(xx.^2+yy.^2)/optics.beamWaist^2);
amplitude(mask2) = optics.region2Amplitude*amplitude(mask2);
[gx,gy] = meshgrid(ix/nx,iy/ny);
validateattributes(optics.gratingCycles,{'numeric'},{'vector','numel',2,'finite'});
commonPhase = 2*pi*(optics.gratingCycles(2)*gx + optics.gratingCycles(1)*gy);
if ~isempty(optics.staticWavefront)
    validateattributes(optics.staticWavefront,{'numeric'}, ...
        {'real','finite','size',[ny nx]});
    commonPhase = commonPhase + optics.staticWavefront;
end
geometry.xSLM = ix*optics.pixelPitch(2);
geometry.ySLM = iy*optics.pixelPitch(1);
geometry.region1 = ~mask2;
geometry.region2 = mask2;
end
