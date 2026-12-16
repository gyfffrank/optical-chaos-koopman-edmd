function result = ideal_map()
%IDEAL_MAP Bifurcation diagram, Lyapunov exponent and regimes of x_(n+1) = cos(g*x_n).
% Writes ideal_map.mat (Figure 2, Table 1 and the numbers of Section 4.1).
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'helpers'));

% First period doubling, from q*tan(q) = 1
[g1,xStar] = firstPeriodDoubling();
fprintf('first period doubling: g1 = %.10f, fixed point x* = %.4f\n',g1,xStar);

% Gain sweep: 2001 gains, three starts, 3000 steps discarded, 2048 averaged, 256 saved
sweep = sweepCosineMap(linspace(0,4,2001),[0.123 -0.71 0.87],3000,2048,256);
g = sweep.gains; lambda = sweep.lyapunov(:,1); period = sweep.period(:,1);
for p = [2 4 8 16]
    fprintf('first gain with period %2d: %.3f\n',p,g(find(period == p,1)));
end
fprintf('first gain with a positive exponent: %.3f\n',g(find(lambda > 0,1)));
band = g > 2 & g < 2.97;
fprintf('gains in (2.00, 2.97) with a negative exponent: %.0f %%\n',100*mean(lambda(band) < 0));
window = g > 2.25 & g < 2.4 & lambda < 0;
fprintf('widest window: g = %.3f to %.3f, lowest period %d\n',min(g(window)),max(g(window)),min(period(window & period > 0)));

% Table 1: seven gains, 3000 steps discarded, 4096 kept
tableGains = [0.5 1 1.4 1.9 2 2.5 2.6];
table1 = zeros(numel(tableGains),4);
for k = 1:numel(tableGains)
    x = simulateCosineMap(0.123,tableGains(k),3000,4096);
    table1(k,:) = [tableGains(k) detectPeriod(x,64,1e-8) lyapunovExponent(x,tableGains(k)) x(end)];
    fprintf('g = %.1f: period %d, Lyapunov exponent %+.3f\n',table1(k,1:3));
end

result = struct('g1',g1,'xStar',xStar,'sweep',sweep,'table1',table1);
save(fullfile(root,'ideal_map.mat'),'result');
end
