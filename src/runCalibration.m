function calibration = runCalibration(io, optics, options, calibrationOptions)
%RUNCALIBRATION Phase scan through the same interface used by the loop.
% Failed scans are returned with passed=false; feedback then refuses to start.
if io.isLive && (~isfield(calibrationOptions,'roiMask') || ...
        ~isfield(options,'enableLive') || ~options.enableLive)
    error('OpticalChaos:LiveDisabled','Live calibration requires opt-in and an actual camera ROI mask.');
end
cleanup = onCleanup(@() io.reset()); %#ok<NASGU>
[mask2,commonPhase] = generateTwoRegionMask(optics);
[~,geometry] = simulateFourierCamera(commonPhase,optics);
if isfield(calibrationOptions,'roiMask')
    geometry.roiMask = logical(calibrationOptions.roiMask);
end
theta = linspace(0,2*pi,calibrationOptions.phaseCount).';
signals = zeros(numel(theta),calibrationOptions.framesPerPhase);
saturated = false; previousId = -Inf;
for k = 1:numel(theta)
    io.displayPhasePattern(mod(commonPhase+theta(k)*mask2,2*pi));
    if options.settlingTime > 0, pause(options.settlingTime); end
    for r = 1:calibrationOptions.framesPerPhase
        [frame,info] = acquireFreshFrame(io,previousId,options);
        previousId = info.frameId;
        saturated = saturated || info.saturated;
        signals(k,r) = sum(frame(geometry.roiMask));
    end
end
fitOptions = struct('minVisibility',calibrationOptions.minVisibility, ...
    'maxRelativeResidual',calibrationOptions.maxRelativeResidual, ...
    'saturationDetected',saturated);
calibration = calibrateInterference(theta,mean(signals,2),fitOptions);
calibration.theta = theta; calibration.signalRepeats = signals;
calibration.roiMask = geometry.roiMask;
calibration.optics = optics;
calibration.virtualOptions = options;
calibration.createdUtc = char(datetime('now','TimeZone','UTC'));
calibration.isSimulation = ~io.isLive;
end
