function [frame, info, discarded] = acquireFreshFrame(io, previousId, options)
%ACQUIREFRESHFRAME Discard configured buffers, then reject stale frame IDs.
for k = 1:options.discardFrames, io.captureCameraFrame(); end
discarded = options.discardFrames;
for attempt = 1:8
    [frame,info] = io.captureCameraFrame();
    required = {'frameId','timestamp','stale','saturated'};
    if ~all(isfield(info,required))
        error('OpticalChaos:FrameMetadata','Camera adapter must return freshness and saturation metadata.');
    end
    if ~info.stale && info.frameId > previousId
        if ~isnumeric(frame) || ~ismatrix(frame) || any(~isfinite(frame(:)))
            error('OpticalChaos:InvalidFrame','Expected a finite numeric 2-D camera frame.');
        end
        return
    end
    discarded = discarded+1;
end
error('OpticalChaos:StaleFrame','No fresh frame after eight attempts.');
end
