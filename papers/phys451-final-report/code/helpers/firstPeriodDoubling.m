function [g1, xStar] = firstPeriodDoubling()
%FIRSTPERIODDOUBLING Gain at which the fixed point of cos(g*x) loses stability.
% With q = g*x and x = cos(q), the condition f'(x) = -1 becomes q*tan(q) = 1.
q = fzero(@(q) q.*tan(q)-1,[0.1 1.4],optimset('TolX',1e-13));
xStar = cos(q);
g1 = q/xStar;
end
