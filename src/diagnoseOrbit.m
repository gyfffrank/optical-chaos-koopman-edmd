function diagnostic = diagnoseOrbit(x, g, b, maxPeriod, tolerance)
%DIAGNOSEORBIT Finite-data period detection and ideal-map stability checks.
% A period is accepted only if the last eight complete cycles agree to an
% absolute tolerance. This is a numerical diagnostic, not proof of chaos.
if nargin < 4, maxPeriod = 64; end
if nargin < 5, tolerance = 1e-8; end
x = x(:);
validateattributes(x,{'numeric'},{'real','finite','nonempty'});
validateattributes(maxPeriod,{'numeric'},{'scalar','integer','positive'});
validateattributes(tolerance,{'numeric'},{'scalar','positive','finite'});
period = 0;
residual = Inf;
for p = 1:min(maxPeriod,floor(numel(x)/8))
    tail = x(end-8*p+1:end);
    mismatch = max(abs(tail(p+1:end)-tail(1:end-p)));
    residual = min(residual,mismatch);
    if mismatch <= tolerance
        period = p;
        residual = mismatch;
        break;
    end
end
lambda = estimateLyapunov(x,g,b);
orbit = [];
multiplier = NaN;
if period > 0
    orbit = x(end-period+1:end);
    multiplier = prod(cosineMapDerivative(orbit,g,b));
    if period == 1
        label = 'fixed point';
    else
        label = sprintf('period %d',period);
    end
elseif lambda > 1e-3
    label = 'chaotic candidate (positive Lyapunov exponent)';
else
    label = 'unresolved / long period / near bifurcation';
end
diagnostic = struct('period',period,'label',label,'lyapunov',lambda, ...
    'repeatResidual',residual,'tolerance',tolerance,'orbit',orbit, ...
    'orbitMultiplier',multiplier,'maxPeriod',maxPeriod);
end
