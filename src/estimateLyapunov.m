function [lambda, diagnostics] = estimateLyapunov(x, g, b)
%ESTIMATELYAPUNOV Mean log(abs(f'(x_n))) for the ideal scalar cosine map.
% Samples run down rows; independent trajectories can occupy columns.
% This is an ideal-map tangent estimate, not an estimator for noisy/delayed
% feedback. Exact zero derivatives give -Inf. Positive subnormal values
% are floored at realmin to avoid numerical underflow in the logarithm.
if nargin < 3, b = 0; end
validateattributes(x,{'numeric'},{'real','finite','nonempty'});
if isvector(x), x = x(:); end
magnitude = abs(cosineMapDerivative(x,g,b));
localStretch = log(max(magnitude,realmin('double')));
localStretch(magnitude == 0) = -Inf;
lambda = mean(localStretch,1);
if nargout > 1
    diagnostics = struct('localLogStretch',localStretch, ...
        'zeroDerivativeCount',sum(magnitude == 0,1), ...
        'flooredDerivativeCount',sum(magnitude > 0 & magnitude < realmin('double'),1), ...
        'sampleCount',size(x,1),'units','per feedback iteration');
end
end
