function camera = virtualCamera(slm, optics, options)
%VIRTUALCAMERA Frames with independent seeded noise and explicit freshness.
% shotNoiseScale uses a Gaussian approximation to photon noise, not poissrnd.
stream = RandStream('mt19937ar','Seed',options.seed);
frameId = 0; attempts = 0; previousFrame = []; previousInfo = [];
optics.visibility = optics.visibility * options.visibility;
model = prepareFourierModel(optics);
camera.captureCameraFrame = @capture;
    function [frame, info] = capture()
        attempts = attempts + 1;
        if ~isempty(previousFrame) && rand(stream) < options.staleFrameProbability
            frame = previousFrame; info = previousInfo; info.stale = true;
            return
        end
        frameId = frameId+1;
        [intensity, optical] = simulateFourierCamera(slm.getPhase(),optics,model);
        drift = max(0,1+options.intensityDriftPerFrame*(attempts-1));
        expected = options.cameraGain*drift*intensity + options.cameraOffset;
        frame = expected + options.readNoiseStd*randn(stream,size(expected)) ...
            + options.shotNoiseScale*sqrt(max(expected,0)).*randn(stream,size(expected));
        saturated = any(frame(:) >= options.saturationLevel);
        frame = min(frame,options.saturationLevel);
        info = struct('frameId',frameId,'timestamp',posixtime(datetime('now','TimeZone','UTC')), ...
            'stale',false,'saturated',saturated, ...
            'latentSignal',sum(expected(optical.roiMask)), ...
            'roiMask',optical.roiMask,'drift',drift);
        previousFrame = frame; previousInfo = info;
    end
end
