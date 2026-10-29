function log = runFeedbackLoop(io, optics, calibration, options)
%RUNFEEDBACKLOOP Display -> settle -> capture -> ROI -> normalize -> update.
% Each row is x_n measured at q_n. Noise is fed back; x is never clipped.
% options.stopRequested may be a user callback returning true to end safely.
if ~isfield(calibration,'passed') || ~calibration.passed || ...
        ~isfinite(calibration.B) || calibration.B <= 0
    error('OpticalChaos:InvalidCalibration','A passing, positive-contrast calibration is required.');
end
if io.isLive && (~isfield(options,'enableLive') || ~options.enableLive)
    error('OpticalChaos:LiveDisabled','Live acquisition is disabled.');
end
cleanup = onCleanup(@() io.reset()); %#ok<NASGU>
[mask2,commonPhase] = generateTwoRegionMask(optics);
n = options.iterations;
names = {'q','theta','signal','x','latentX','timestamp','frameId','discarded','saturated'};
for k = 1:numel(names), log.(names{k}) = nan(n,1); end
log.rawFrames = {}; log.rawFrameIterations = [];
q = mod(options.q0,2*pi); previousId = -Inf; completed = 0;
for k = 1:n
    if isfield(options,'stopRequested') && options.stopRequested(), break; end
    theta = mod(q-calibration.delta,2*pi);
    io.displayPhasePattern(mod(commonPhase+theta*mask2,2*pi));
    if options.settlingTime > 0, pause(options.settlingTime); end
    [frame,info,discarded] = acquireFreshFrame(io,previousId,options);
    if info.saturated && options.stopOnSaturation
        error('OpticalChaos:Saturation','Saturated camera frame at iteration %d.',k);
    end
    previousId = info.frameId;
    signal = sum(frame(calibration.roiMask));
    x = (signal-calibration.A)/calibration.B;
    log.q(k) = q; log.theta(k) = theta; log.signal(k) = signal; log.x(k) = x;
    if isfield(info,'latentSignal')
        log.latentX(k) = (info.latentSignal-calibration.A)/calibration.B;
    end
    log.timestamp(k) = info.timestamp; log.frameId(k) = info.frameId;
    log.discarded(k) = discarded; log.saturated(k) = info.saturated;
    if options.rawFrameStride > 0 && mod(k-1,options.rawFrameStride)==0
        log.rawFrames{end+1} = frame; %#ok<AGROW>
        log.rawFrameIterations(end+1) = k; %#ok<AGROW>
    end
    q = mod(options.b+options.g*x,2*pi);
    completed = k;
end
for k = 1:numel(names), log.(names{k}) = log.(names{k})(1:completed); end
log.options = options; log.calibration = calibration;
log.completedIterations = completed; log.nextQ = q;
log.isSimulation = ~io.isLive;
end
