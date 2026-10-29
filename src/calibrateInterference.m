function calibration = calibrateInterference(theta, signal, options)
%CALIBRATEINTERFERENCE Least-squares sinusoid with explicit failure flags.
% S(theta)=A+C*cos(theta)+D*sin(theta)=A+B*cos(theta+delta).
% saturationLevel refers to the supplied SIGNAL; camera pixel saturation
% must also be checked before ROI summation and passed as saturationDetected.
% Signal columns may represent repeated captures; they are averaged by phase.
if nargin < 3, options = struct(); end
options = setDefault(options,'saturationLevel',Inf);
options = setDefault(options,'saturationDetected',false);
options = setDefault(options,'minVisibility',0.01);
options = setDefault(options,'minContrast',1e-12);
options = setDefault(options,'maxRelativeResidual',0.05);
theta = theta(:);
validateattributes(theta,{'numeric'},{'real','finite','vector','nonempty'});
if isvector(signal), signal = signal(:); end
validateattributes(signal,{'numeric'},{'real','finite','2d','nonempty'});
if size(signal,1)~=numel(theta)
    error('opticalChaos:CalibrationDimensions','Signal rows must match phase samples.');
end
if numel(theta)<4
    error('opticalChaos:CalibrationSamples','At least four phase samples are required.');
end
observed = mean(signal,2);
design = [ones(size(theta)) cos(theta) sin(theta)];
if rank(design)<3
    error('opticalChaos:CalibrationPhases','Phases must identify constant, cosine and sine components.');
end
coefficients = design\observed;
calibration.A = coefficients(1);
calibration.C = coefficients(2);
calibration.D = coefficients(3);
calibration.B = hypot(coefficients(2),coefficients(3));
calibration.delta = atan2(-coefficients(3),coefficients(2));
calibration.theta = theta;
calibration.signal = observed;
calibration.fitted = design*coefficients;
calibration.residuals = observed-calibration.fitted;
calibration.rmse = sqrt(mean(calibration.residuals.^2));
calibration.relativeResidual = calibration.rmse/max(calibration.B,realmin);
calibration.visibility = calibration.B/max(abs(calibration.A),realmin);
calibration.saturated = logical(options.saturationDetected) || ...
    any(signal(:)>=options.saturationLevel);
calibration.conditionNumber = cond(design);
calibration.passed = true;
calibration.failureReasons = {};
if calibration.A<=0
    calibration.failureReasons{end+1} = 'Nonpositive mean intensity.';
end
if calibration.B<=options.minContrast || calibration.visibility<options.minVisibility
    calibration.failureReasons{end+1} = 'Insufficient interference contrast.';
end
if calibration.saturated
    calibration.failureReasons{end+1} = 'Saturated measurement detected.';
end
if calibration.relativeResidual>options.maxRelativeResidual
    calibration.failureReasons{end+1} = 'Sinusoidal fit residual exceeds the configured tolerance.';
end
calibration.passed = isempty(calibration.failureReasons);
calibration.options = options;
end

function s = setDefault(s,name,value)
if ~isfield(s,name), s.(name)=value; end
end
