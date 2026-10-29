function model = prepareFourierModel(optics)
%PREPAREFOURIERMODEL Precompute geometry for repeated virtual camera captures.
% Rebuild this object whenever beam, ROI, or geometrical settings change.
[model.mask2,model.commonPhase,model.amplitude,model.geometry] = ...
    generateTwoRegionMask(optics);
validateattributes(optics.wavelength,{'numeric'},{'scalar','positive','finite'});
validateattributes(optics.focalLength,{'numeric'},{'scalar','positive','finite'});
ny = optics.gridSize(1); nx = optics.gridSize(2);
model.xFocal = (-floor(nx/2):ceil(nx/2)-1) * ...
    optics.wavelength*optics.focalLength/(nx*optics.pixelPitch(2));
model.yFocal = (-floor(ny/2):ceil(ny/2)-1) * ...
    optics.wavelength*optics.focalLength/(ny*optics.pixelPitch(1));
if ~isempty(optics.roiMask)
    validateattributes(optics.roiMask,{'logical','numeric'}, ...
        {'size',[ny nx],'binary'});
    roi = logical(optics.roiMask);
else
    validateattributes(optics.roiHalfWidth,{'numeric'}, ...
        {'numel',2,'integer','nonnegative','finite'});
    center = optics.roiCenter;
    if isempty(center)
        center = floor([ny nx]/2)+1+round(optics.gratingCycles);
    end
    validateattributes(center,{'numeric'},{'numel',2,'integer','positive','finite'});
    rows = center(1)+(-optics.roiHalfWidth(1):optics.roiHalfWidth(1));
    cols = center(2)+(-optics.roiHalfWidth(2):optics.roiHalfWidth(2));
    if any(rows<1 | rows>ny) || any(cols<1 | cols>nx)
        error('opticalChaos:InvalidROI','The entire rectangular ROI must lie inside the camera grid.');
    end
    roi = false(ny,nx); roi(rows,cols) = true;
end
if ~any(roi(:)) || all(roi(:))
    error('opticalChaos:InvalidROI','Feedback requires a nonempty, finite ROI smaller than the full plane.');
end
model.roiMask = roi;
model.totalInputPower = sum(abs(model.amplitude(:)).^2);
model.gridSize = [ny nx];
end
