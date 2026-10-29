function log = run_hardware_experiment(cfg, callbacks, calibration)
%RUN_HARDWARE_EXPERIMENT Disabled until actual adapters and calibration exist.
if nargin < 1, cfg = setupProject(); end
if ~cfg.hardware.enableLive
    error('OpticalChaos:LiveDisabled','This project defaults to simulation. See docs/HARDWARE_INTEGRATION.md.');
end
if nargin < 3 || ~isfield(calibration,'isSimulation') || calibration.isSimulation
    error('OpticalChaos:InvalidCalibration','A measured hardware calibration is required.');
end
safePattern = cfg.hardware.safePhase;
if isscalar(safePattern), safePattern = safePattern*ones(cfg.optics.gridSize); end
io = createHardwareAdapter(callbacks,safePattern,true);
options = cfg.virtual; options.enableLive = true;
log = runFeedbackLoop(io,cfg.optics,calibration,options);
save(fullfile(cfg.resultsDir,'hardware_experiment.mat'),'log','cfg','-v7');
end
