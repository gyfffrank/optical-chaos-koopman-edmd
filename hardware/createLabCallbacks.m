function [callbacks, monitor] = createLabCallbacks(bench, slmCfg, cam, backend)
%CREATELABCALLBACKS The two live callbacks: display(phase) and [frame,info]=capture().
% display  takes radians, checks the panel size, applies the active region and
%          hands the phase to backend.display (PHYS-410 optics.display), which
%          applies the wavelength LUT: gray = uint8(phase/(2*pi)*modMaxGray).
% capture  takes one software-triggered raw Bayer frame through
%          backend.cameraCapture (PHYS-410 camera.capture), returns the red
%          samples as double DN (cropped, background subtracted) and metadata.
% Freshness. camera.capture arms the camera, issues one software trigger and
% returns that single frame, so a frame is exposed after the call starts. It
% does not expose the SDK frame number, so frameId counts delivered buffers.
% A frame is reported stale when the trigger came sooner than the settling
% time after the last display, or when the raw buffer is bit-identical to the
% previous one (a repeated buffer; sensor noise makes equal frames implausible).
% Saturation is decided on raw samples of every colour inside the returned
% window, before background subtraction.
panel = [slmCfg.slmResV slmCfg.slmResH];
if ~isempty(bench.activeRegion)
    validateattributes(bench.activeRegion,{'logical','numeric'},{'binary','size',panel});
end
validateattributes(bench.redParity,{'numeric'},{'numel',2,'integer','>=',1,'<=',2});
validateattributes(bench.saturationThreshold,{'numeric'},{'scalar','positive','finite'});
clock0 = tic;
state = struct('displays',0,'captures',0,'frameId',0,'staleFrames',0, ...
    'saturatedFrames',0,'lastDisplay',NaN,'frameSize',[],'rawSaved',0);
previousRaw = []; roiMask = []; fid = -1;
if ~isempty(bench.logFile)
    fid = fopen(bench.logFile,'a');
    if fid < 0, error('OpticalChaos:LabLog','Cannot open %s.',bench.logFile); end
    fprintf(fid,'frameId,timestampUtc,displayIndex,sinceDisplay_s,windowMaxDN,frameMaxDN,roiSum,stale,saturated\n');
end
if bench.rawStride > 0 && ~isempty(bench.rawDir) && ~isfolder(bench.rawDir), mkdir(bench.rawDir); end
callbacks.display = @displayPhase;
callbacks.capture = @capture;
monitor.stats = @getStats; % nested: an anonymous handle would freeze the counters
monitor.setRoiMask = @setRoiMask;
monitor.close = @closeLog;

    function displayPhase(phase)
        validateattributes(phase,{'numeric'},{'2d','real','finite'});
        if ~isequal(size(phase),panel)
            error('OpticalChaos:SlmSize','Phase pattern is %d-by-%d; the SLM panel is %d-by-%d.', ...
                size(phase,1),size(phase,2),panel(1),panel(2));
        end
        phase = mod(double(phase),2*pi);
        if ~isempty(bench.activeRegion), phase(~logical(bench.activeRegion)) = 0; end
        backend.display(phase,slmCfg);
        state.displays = state.displays+1;
        state.lastDisplay = toc(clock0);
    end

    function [frame,info] = capture()
        started = toc(clock0);
        raw = backend.cameraCapture(cam);
        timestamp = posixtime(datetime('now','TimeZone','UTC'));
        if ~isa(raw,'uint16') || ~ismatrix(raw) || isempty(raw)
            error('OpticalChaos:RawFrame','The camera backend must return a nonempty 2-D uint16 raw buffer.');
        end
        if isempty(state.frameSize)
            state.frameSize = size(raw);
        elseif ~isequal(size(raw),state.frameSize)
            error('OpticalChaos:RawFrame','Raw frame size changed during the run.');
        end
        redRows = bench.redParity(1):2:size(raw,1);
        redCols = bench.redParity(2):2:size(raw,2);
        [redRows,rawRows] = window(redRows,bench.cropRows,size(raw,1),'cropRows');
        [redCols,rawCols] = window(redCols,bench.cropCols,size(raw,2),'cropCols');
        windowMax = double(max(max(raw(rawRows,rawCols))));
        frameMax = double(max(raw(:)));
        saturated = windowMax >= bench.saturationThreshold;
        sinceDisplay = started-state.lastDisplay;
        reason = '';
        if sinceDisplay < 0.9*bench.settlingTime
            reason = 'trigger before the SLM settling time';
        elseif ~isempty(previousRaw) && isequal(raw,previousRaw)
            reason = 'raw buffer identical to the previous frame';
        end
        stale = ~isempty(reason);
        previousRaw = raw;
        state.captures = state.captures+1;
        state.frameId = state.frameId+1;
        state.staleFrames = state.staleFrames+stale;
        state.saturatedFrames = state.saturatedFrames+saturated;
        frame = double(raw(redRows,redCols))-bench.cameraBackground;
        info = struct('frameId',state.frameId,'timestamp',timestamp,'stale',stale, ...
            'saturated',saturated,'staleReason',reason,'windowMaxDN',windowMax, ...
            'frameMaxDN',frameMax,'sinceDisplay_s',sinceDisplay,'displayIndex',state.displays);
        roiSum = NaN;
        if ~isempty(roiMask) && isequal(size(roiMask),size(frame)), roiSum = sum(frame(roiMask)); end
        if fid >= 0
            fprintf(fid,'%d,%.6f,%d,%.4f,%g,%g,%.10g,%d,%d\n',info.frameId,timestamp, ...
                state.displays,sinceDisplay,windowMax,frameMax,roiSum,stale,saturated);
        end
        if bench.rawStride > 0 && ~isempty(bench.rawDir) && mod(state.frameId-1,bench.rawStride)==0
            save(fullfile(bench.rawDir,sprintf('raw_%07d.mat',state.frameId)),'raw','info','-v7');
            state.rawSaved = state.rawSaved+1;
        end
    end

    function snapshot = getStats()
        snapshot = state;
    end

    function setRoiMask(mask)
        roiMask = logical(mask);
    end

    function closeLog()
        if fid >= 0, fclose(fid); fid = -1; end
    end
end

function [redIndex,rawIndex] = window(redIndex,crop,rawLength,name)
% Crop limits count red samples; rawIndex is the raw footprint of the window.
if ~isempty(crop)
    validateattributes(crop,{'numeric'},{'numel',2,'integer','positive','increasing'});
    if crop(2) > numel(redIndex)
        error('OpticalChaos:BenchConfig','%s exceeds the %d red samples of the frame.',name,numel(redIndex));
    end
    redIndex = redIndex(crop(1):crop(2));
end
rawIndex = max(1,redIndex(1)-1):min(rawLength,redIndex(end)+1);
end
