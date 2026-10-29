function result = findBifurcation()
%FINDBIFURCATION First flip of the positive fixed point, for b=0.
% With q=g*x and x=cos(q), f'(x)=-1 gives q*tan(q)=1.
% Solve this equation independently; the quoted reference is only checked.
options = optimset('TolX',1e-13);
[q,residual,exitflag] = fzero(@(q) q.*tan(q)-1,[0.1 1.4],options);
x = cos(q);
g = q/x;
reference = 1.3191565;
result = struct('g',g,'x',x,'q',q,'b',0, ...
    'multiplier',cosineMapDerivative(x,g,0), ...
    'fixedPointResidual',cos(g*x)-x,'rootResidual',residual, ...
    'exitflag',exitflag,'reference',reference, ...
    'referenceAbsoluteError',abs(g-reference), ...
    'referenceVerified',abs(g-reference)<1e-7);
if exitflag <= 0 || ~result.referenceVerified
    error('OpticalChaos:BifurcationRoot','Period-doubling root verification failed.');
end
end
