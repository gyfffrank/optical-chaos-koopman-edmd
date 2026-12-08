function session = openLabBench(bench, enableLive, backend)
%OPENLABBENCH Open the camera and build the live callbacks. Explicit opt-in only.
%   session = openLabBench(bench,true) uses the PHYS-410 functions on the lab PC.
%   A third argument injects a backend struct (offline tests): fields
%   slmConfig(), hardwareConfig(), cameraInit(hw), cameraCapture(cam),
%   cameraClose(cam), display(phase,slmCfg), closeDisplay().
% session.callbacks  display/capture for createHardwareAdapter
% session.metadata   hardwareCalibrationTemplate filled with the bench values
% session.close()    closes the frame log, the camera and the SLM window
if nargin < 2 || ~isequal(enableLive,true)
    error('OpticalChaos:LiveDisabled','Live acquisition must be explicitly enabled.');
end
if isempty(bench.exposure_us) || ~isscalar(bench.exposure_us) || ~(bench.exposure_us > 0)
    error('OpticalChaos:BenchConfig','Set bench.exposure_us (microseconds) before opening the bench.');
end
injected = nargin >= 3 && ~isempty(backend);
if ~injected, backend = phys410Backend(bench); end
names = {'slmConfig','hardwareConfig','cameraInit','cameraCapture','cameraClose','display','closeDisplay'};
for k = 1:numel(names)
    if ~isfield(backend,names{k}) || ~isa(backend.(names{k}),'function_handle')
        error('OpticalChaos:MissingAdapter','Backend lacks the function %s.',names{k});
    end
end
slmCfg = backend.slmConfig();
hw = backend.hardwareConfig();
hw.camera.exposureTime_us = bench.exposure_us;
hw.camera.gain = bench.gain;
cam = backend.cameraInit(hw);
try
    exposure = double(cam.device.ExposureTime_us);
    gain = double(cam.device.Gain);
    % The camera rounds the exposure to its own step (300 us read back as 294 us
    % in PHYS-410), so 5 % is allowed; the metadata keeps what it actually used.
    if abs(exposure-bench.exposure_us) > 0.05*bench.exposure_us || gain ~= bench.gain
        error('OpticalChaos:BenchConfig','Camera did not accept the settings (asked %g us, gain %g; got %g us, gain %g).', ...
            bench.exposure_us,bench.gain,exposure,gain);
    end
    [callbacks,monitor] = createLabCallbacks(bench,slmCfg,cam,backend);
catch err
    try backend.cameraClose(cam); catch, end
    rethrow(err);
end
metadata = hardwareCalibrationTemplate();
metadata.slmPixelDimensions = [slmCfg.slmResV slmCfg.slmResH];
metadata.slmPixelPitch = slmCfg.slmPixelSize;
metadata.slmScreen = slmCfg.slmScreen;
if isempty(bench.activeRegion)
    metadata.validActiveRegion = 'whole panel';
else
    metadata.validActiveRegion = logical(bench.activeRegion);
end
metadata.wavelength = slmCfg.lambda;
metadata.phaseToGrayscaleLUT = struct('type','linear','modMaxGray',slmCfg.modMaxGray, ...
    'formula','gray = uint8(phase/(2*pi)*modMaxGray), phase in [0,2*pi)', ...
    'phaseStep_rad',2*pi/slmCfg.modMaxGray,'invertPhase',slmCfg.invertPhase, ...
    'source','PHYS-410 slm_config / optics.modMaxGray table');
metadata.cameraBackground = bench.cameraBackground;
metadata.cameraGain = gain;
metadata.saturationThreshold = bench.saturationThreshold;
metadata.settlingTime = bench.settlingTime;
metadata.discardFrames = bench.discardFrames;
metadata.acquisitionParameters = struct('exposure_us',exposure,'requestedExposure_us',bench.exposure_us, ...
    'gain',gain,'redParity',bench.redParity,'cropRows',bench.cropRows,'cropCols',bench.cropCols, ...
    'fullScaleDN',bench.fullScaleDN,'frameUnits','raw red-site DN minus cameraBackground', ...
    'trigger','one software trigger per frame (PHYS-410 camera.capture)', ...
    'gratingFromLab',bench.useLabGrating,'splitOffset_px',bench.splitOffset_px, ...
    'openedUtc',char(datetime('now','TimeZone','UTC')),'backend','PHYS-410');
if injected, metadata.acquisitionParameters.backend = 'injected (offline test)'; end
closed = false;
session = struct('callbacks',callbacks,'monitor',monitor,'metadata',metadata, ...
    'slmConfig',slmCfg,'bench',bench,'isInjected',injected);
session.close = @closeSession;

    function closeSession()
        if closed, return; end
        closed = true;
        try monitor.close(); catch, end
        try backend.cameraClose(cam); catch, end
        try backend.closeDisplay(); catch, end
    end
end

function backend = phys410Backend(bench)
root = bench.phys410Root;
needed = {'+optics','+camera','slm_config.m','thorlab_hardware_config.m'};
if isempty(root) || ~isfolder(root) || ~all(cellfun(@(n) exist(fullfile(root,n),'file')>0 || isfolder(fullfile(root,n)),needed))
    error('OpticalChaos:BenchConfig', ...
        ['bench.phys410Root must be the PHYS-410 clone (branch arc-rays) holding +optics, +camera, ' ...
         'slm_config.m and thorlab_hardware_config.m. Set it, or the environment variable PHYS410_ROOT.']);
end
addpath(root);
backend.slmConfig = @() slm_config(bench.slmDevice,bench.wavelength);
backend.hardwareConfig = @() thorlab_hardware_config();
backend.cameraInit = @(hw) camera.init(hw);
backend.cameraCapture = @captureRaw;
backend.cameraClose = @(cam) camera.close(cam);
backend.display = @(phase,slmCfg) optics.display(phase,slmCfg);
backend.closeDisplay = @() optics.close();
end

function raw = captureRaw(cam)
[~,raw] = camera.capture(cam,''); % raw Bayer counts; RGB processing skipped
end
