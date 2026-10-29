function y = iterateCosineMap(x, g, b)
%ITERATECOSINEMAP One feedback iteration x_(n+1) = cos(b + g*x_n).
% Inputs may be scalars or arrays with compatible implicit-expansion sizes.
% g and b are in radians; x is dimensionless intensity contrast.
if nargin < 3, b = 0; end
validateattributes(x,{'numeric'},{'real','finite'},mfilename,'x');
validateattributes(g,{'numeric'},{'real','finite'},mfilename,'g');
validateattributes(b,{'numeric'},{'real','finite'},mfilename,'b');
y = cos(b + g.*x);
end
