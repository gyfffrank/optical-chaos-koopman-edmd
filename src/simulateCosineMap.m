function [x, info] = simulateCosineMap(x0, g, b, nTransient, nSamples)
%SIMULATECOSINEMAP Save nSamples consecutive scalar states as a column.
% Exactly nTransient map updates are discarded. x(1) is x_nTransient,
% so nTransient=0 includes x0 and nSamples=M+1 supplies M EDMD pairs.
validateattributes(x0,{'numeric'},{'real','finite','scalar','>=',-1,'<=',1});
validateattributes(g,{'numeric'},{'real','finite','scalar'});
validateattributes(b,{'numeric'},{'real','finite','scalar'});
validateattributes(nTransient,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(nSamples,{'numeric'},{'scalar','integer','positive'});
state = double(x0);
for n = 1:nTransient
    state = cos(b + g*state);
end
x = zeros(nSamples,1);
x(1) = state;
for n = 2:nSamples
    x(n) = cos(b + g*x(n-1));
end
if nargout > 1
    info = struct('x0',x0,'g',g,'b',b,'nTransient',nTransient, ...
        'nSamples',nSamples,'firstSavedIteration',nTransient);
end
end
