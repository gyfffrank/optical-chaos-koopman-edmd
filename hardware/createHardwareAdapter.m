function io = createHardwareAdapter(callbacks, safePattern, enableLive)
%CREATEHARDWAREADAPTER Explicit opt-in; makes no vendor SDK assumptions.
% callbacks.display accepts radians; callbacks.capture returns frame + info.
if nargin < 3 || ~isequal(enableLive,true)
    error('OpticalChaos:LiveDisabled','Live acquisition must be explicitly enabled.');
end
if ~isfield(callbacks,'display') || ~isa(callbacks.display,'function_handle') || ...
        ~isfield(callbacks,'capture') || ~isa(callbacks.capture,'function_handle')
    error('OpticalChaos:MissingAdapter','Both display and capture callbacks are required.');
end
validateattributes(safePattern,{'numeric'},{'2d','real','finite','nonempty'});
io.displayPhasePattern = @(phase) displayPhasePattern(phase,callbacks.display);
io.captureCameraFrame = @() captureCameraFrame(callbacks.capture);
io.reset = @() displayPhasePattern(safePattern,callbacks.display);
io.isLive = true;
end
