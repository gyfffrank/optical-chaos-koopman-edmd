function x = simulateCosineMap(x0, g, nTransient, nSamples)
%SIMULATECOSINEMAP One trajectory of x_(n+1) = cos(g*x_n) as a column.
% nTransient steps are discarded; x(1) is the state after them.
state = x0;
for n = 1:nTransient
    state = cos(g*state);
end
x = zeros(nSamples,1);
x(1) = state;
for n = 2:nSamples
    x(n) = cos(g*x(n-1));
end
end
