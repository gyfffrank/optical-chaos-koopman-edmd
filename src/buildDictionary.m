function Psi = buildDictionary(x, type, degree)
%BUILDDICTIONARY Lift scalar states; samples are rows, observables columns.
% Polynomial/Chebyshev: [1,x,...] with degree+1 columns. Trigonometric:
% [1,cos(q),sin(q),...,cos(degree*q),sin(degree*q)]. Linear: x only (DMD).
% Chebyshev inputs are normally normalized contrasts in [-1,1]. Inputs are
% never clipped; evaluating outside that range may produce large values.
if nargin < 2, type = 'chebyshev'; end
if nargin < 3, degree = 10; end
validateattributes(x,{'numeric'},{'real','finite','vector','nonempty'});
validateattributes(degree,{'numeric'},{'scalar','integer','nonnegative'});
x = double(x(:));
switch lower(char(type))
    case {'polynomial','monomial'}
        Psi = ones(numel(x),degree+1);
        for j = 1:degree, Psi(:,j+1) = x.*Psi(:,j); end
    case 'chebyshev'
        Psi = ones(numel(x),degree+1);
        if degree >= 1, Psi(:,2) = x; end
        for j = 2:degree
            Psi(:,j+1) = 2*x.*Psi(:,j)-Psi(:,j-1);
        end
    case {'trigonometric','phase'}
        Psi = ones(numel(x),2*degree+1);
        for j = 1:degree
            Psi(:,2*j) = cos(j*x); Psi(:,2*j+1) = sin(j*x);
        end
    case 'linear'
        Psi = x;
    otherwise
        error('EDMD:UnknownDictionary','Unknown dictionary: %s',char(type));
end
end
