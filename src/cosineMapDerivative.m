function derivative = cosineMapDerivative(x, g, b)
%COSINEMAPDERIVATIVE Analytical derivative with respect to the state x.
if nargin < 3, b = 0; end
derivative = -g.*sin(b + g.*x);
end
