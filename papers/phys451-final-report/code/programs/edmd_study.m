function result = edmd_study()
%EDMD_STUDY EDMD on simulated trajectories of the cosine map at four gains.
% Writes edmd_study.mat (Figure 4 and the numbers of Section 4.3).
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'helpers'));

degree = 12; ridge = 1e-10; trainLength = 80; horizon = 60;
gains = [0.5 1.4 1.9 2.0];
trainStarts = linspace(-0.97,0.97,24);          % 24 training trajectories of 80 steps
testStarts = linspace(-0.943,0.951,19);         % 19 other starts, used only for testing
rmse = @(a,b) sqrt(mean((a-b).^2,2));

regimes = struct('gain',{},'eigenvalues',{},'attractorEigenvalues',{},'rank',{},'attractorRank',{}, ...
    'period',{},'rootDistance',{},'conditionNumber',{},'polynomialConditionNumber',{},'rmse',{},'linearRMSE',{},'spread',{});
for k = 1:numel(gains)
    g = gains(k);
    [X,Y] = trainingPairs(trainStarts,g,trainLength);
    truth = trueForecast(testStarts,g,horizon);
    model = fitEDMD(X,Y,'chebyshev',degree,ridge);
    polynomial = fitEDMD(X,Y,'polynomial',degree,ridge);
    linear = fitEDMD(X,Y,'linear',1,0);

    % Fit on the attractor alone: a period-p orbit should give the p-th roots of unity
    orbit = simulateCosineMap(0.317,g,4000,2049);
    attractor = fitEDMD(orbit(1:end-1),orbit(2:end),'chebyshev',degree,ridge);
    period = detectPeriod(orbit(end-1023:end),32,1e-8);
    rootDistance = NaN;
    if period > 0
        roots = exp(2i*pi*(0:period-1)'/period);
        rootDistance = max(min(abs(roots-attractor.eigenvalues.'),[],2));
    end

    regimes(k) = struct('gain',g,'eigenvalues',model.eigenvalues,'attractorEigenvalues',attractor.eigenvalues, ...
        'rank',model.rank,'attractorRank',attractor.rank,'period',period,'rootDistance',rootDistance, ...
        'conditionNumber',model.conditionNumber,'polynomialConditionNumber',polynomial.conditionNumber, ...
        'rmse',rmse(predictEDMD(model,testStarts,horizon),truth), ...
        'linearRMSE',rmse(predictEDMD(linear,testStarts,horizon),truth),'spread',std(truth(21:end,:),0,'all'));
    fprintf(['g = %.1f: condition %.0f (monomials %.2g); attractor rank %d, period %d, distance to roots of unity %.1g;\n' ...
        '         rms error at 1, 10, 60 steps: %.2g, %.2g, %.2g; linear model at 1 step: %.2f; spread of the data %.2f\n'], ...
        g,model.conditionNumber,polynomial.conditionNumber,attractor.rank,period,rootDistance, ...
        regimes(k).rmse([2 11 61]),regimes(k).linearRMSE(2),regimes(k).spread);
end

% Degree of the dictionary at g = 2: conditioning and forecast error at 1 and 10 steps
[X,Y] = trainingPairs(trainStarts,2,trainLength);
truth = trueForecast(testStarts,2,horizon);
degrees = [1 2 4 8 12 20 30]; degreeTable = zeros(numel(degrees),4);
for j = 1:numel(degrees)
    model = fitEDMD(X,Y,'chebyshev',degrees(j),ridge);
    forecastError = rmse(predictEDMD(model,testStarts,horizon),truth);
    degreeTable(j,:) = [degrees(j) model.conditionNumber forecastError(2) forecastError(11)];
    fprintf('degree %2d: condition %.2g, rms error at 1 step %.2g, at 10 steps %.2g\n',degreeTable(j,:));
end

result = struct('gains',gains,'degree',degree,'ridge',ridge,'horizon',horizon,'regimes',regimes,'degreeTable',degreeTable);
save(fullfile(root,'edmd_study.mat'),'result');
end

function [X,Y] = trainingPairs(starts, g, nSteps)
% Snapshot pairs (x_n, x_(n+1)) from each trajectory, transients included; no pair crosses trajectories.
X = zeros(nSteps,numel(starts)); Y = X;
for j = 1:numel(starts)
    x = simulateCosineMap(starts(j),g,0,nSteps+1);
    X(:,j) = x(1:end-1); Y(:,j) = x(2:end);
end
X = X(:); Y = Y(:);
end

function truth = trueForecast(starts, g, horizon)
% The map itself iterated from each start: row h+1 is the state after h steps.
truth = zeros(horizon+1,numel(starts)); truth(1,:) = starts;
for h = 1:horizon
    truth(h+1,:) = cos(g*truth(h,:));
end
end
