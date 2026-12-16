function sweep = sweepCosineMap(gains, x0, nTransient, nSamples, nSaved)
%SWEEPCOSINEMAP Iterate the map at many gains at once (rows) from several starts (columns).
% sweep.states    numel(gains)-by-nSaved-by-numel(x0), the last nSaved states
% sweep.lyapunov  mean of ln|g*sin(g*x)| over nSamples steps after the transient
% sweep.period    period detected in the saved states (0 = none up to 32)
gains = gains(:);
state = repmat(x0(:).',numel(gains),1);
for n = 1:nTransient
    state = cos(gains.*state);
end
states = zeros(numel(gains),nSaved,numel(x0));
logSum = zeros(size(state));
for n = 1:nSamples
    logSum = logSum + log(abs(gains.*sin(gains.*state)));
    if n > nSamples-nSaved
        states(:,n-(nSamples-nSaved),:) = reshape(state,numel(gains),1,[]);
    end
    state = cos(gains.*state);
end
period = zeros(size(state));
for p = 1:min(32,floor(nSaved/8))
    tail = states(:,end-8*p+1:end,:);
    mismatch = reshape(max(abs(tail(:,p+1:end,:)-tail(:,1:end-p,:)),[],2),numel(gains),[]);
    period(period == 0 & mismatch < 1e-8) = p;
end
sweep = struct('gains',gains,'states',states,'lyapunov',logSum/nSamples,'period',period);
end
