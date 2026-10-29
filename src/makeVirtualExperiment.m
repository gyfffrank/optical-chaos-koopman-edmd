function io = makeVirtualExperiment(optics, options)
%MAKEVIRTUALEXPERIMENT Same two operations required of future hardware.
validateattributes(options.settlingFraction,{'numeric'},{'>',0,'<=',1});
validateattributes(options.staleFrameProbability,{'numeric'},{'>=',0,'<',1});
validateattributes(options.visibility,{'numeric'},{'>=',0,'<=',1});
validateattributes(options.phaseLevels,{'numeric'},{'scalar','integer','nonnegative'});
slm = virtualSLM(zeros(optics.gridSize),options);
camera = virtualCamera(slm,optics,options);
io.displayPhasePattern = slm.displayPhasePattern;
io.captureCameraFrame = camera.captureCameraFrame;
safePhase = 0;
if isfield(options,'safePhase'), safePhase = options.safePhase; end
io.reset = @() slm.resetToPhase(safePhase);
io.isLive = false;
end
