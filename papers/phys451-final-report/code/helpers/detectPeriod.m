function period = detectPeriod(x, maxPeriod, tolerance)
%DETECTPERIOD Smallest p for which the last eight cycles of x repeat within tolerance.
% Returns 0 when no period up to maxPeriod is found.
x = x(:);
period = 0;
for p = 1:min(maxPeriod,floor(numel(x)/8))
    tail = x(end-8*p+1:end);
    if max(abs(tail(p+1:end)-tail(1:end-p))) <= tolerance
        period = p;
        return;
    end
end
end
