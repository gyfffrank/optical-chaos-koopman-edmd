function result = run_edmd_study(cfg)
%RUN_EDMD_STUDY Reproduce spectra, forecasts, and EDMD sensitivity figures.
% Independent initial conditions define train and validation trajectories.
% No validation samples enter fitting or parameter choice. Training contains
% transients. Separate attractor-only fits expose limited observable rank.
if nargin < 1, cfg = setupProject(); end
rng(451,'twister');
settings = struct('degree',12,'ridge',1e-10,'trainLength',80, ...
    'trainTrajectories',24,'horizon',60);
if isfield(cfg,'edmd')
    names = fieldnames(settings);
    for k = 1:numel(names)
        if isfield(cfg.edmd,names{k}), settings.(names{k}) = cfg.edmd.(names{k}); end
    end
end
gains = [0.5 1.4 1.9 2.0];
trainSeeds = linspace(-0.97,0.97,settings.trainTrajectories);
validationSeeds = linspace(-0.943,0.951,19);
assert(~any(ismember(validationSeeds,trainSeeds)),'Train/validation seeds overlap.');
opts = struct('dictionary','chebyshev','degree',settings.degree,'ridge',settings.ridge);
result = struct('settings',settings,'gains',gains,'trainSeeds',trainSeeds, ...
    'validationSeeds',validationSeeds,'regimes',[]);
for k = 1:numel(gains)
    g = gains(k);
    [X,Y] = trainingPairs(trainSeeds,g,settings.trainLength);
    model = fitEDMD(X,Y,opts);
    polyOpts = opts; polyOpts.dictionary = 'polynomial';
    polynomial = fitEDMD(X,Y,polyOpts);
    linear = fitEDMD(X,Y,struct('dictionary','linear','degree',1,'ridge',0));
    truth = directForecast(validationSeeds,g,settings.horizon);
    prediction = predictEDMD(model,validationSeeds,settings.horizon);
    polynomialPrediction = predictEDMD(polynomial,validationSeeds,settings.horizon);
    linearPrediction = predictEDMD(linear,validationSeeds,settings.horizon);
    orbit = simulateCosineMap(0.317,g,0,4000,2049);
    attractorModel = fitEDMD(orbit(1:end-1),orbit(2:end),opts);
    p = detectPeriod(orbit,32,1e-8);
    roots = []; rootDistances = [];
    if p > 0
        roots = exp(2i*pi*(0:p-1)'/p);
        rootDistances = min(abs(roots-attractorModel.eigenvalues.'),[],2);
    end
    regime = struct('gain',g,'model',model,'polynomialModel',polynomial, ...
        'linearDMD',linear,'attractorModel',attractorModel, ...
        'detectedPeriod',p,'rootsOfUnity',roots,'rootDistances',rootDistances, ...
        'truth',truth,'prediction',prediction, ...
        'polynomialPrediction',polynomialPrediction,'linearPrediction',linearPrediction, ...
        'rmse',sqrt(mean((prediction-truth).^2,2)), ...
        'polynomialRMSE',sqrt(mean((polynomialPrediction-truth).^2,2)), ...
        'linearRMSE',sqrt(mean((linearPrediction-truth).^2,2)));
    result.regimes = [result.regimes regime]; %#ok<AGROW>
    fprintf('EDMD g=%.1f: rank %d/%d, cond %.3g, attractor rank %d, period %d, h=1 RMSE %.3g\n', ...
        g,model.rank,model.nObservables,model.conditionNumber, ...
        attractorModel.rank,p,regime.rmse(2));
end

fig = newFigure('EDMD spectra',[100 100 1100 800]);
tiledlayout(2,2,'TileSpacing','compact');
t = linspace(0,2*pi,300);
for k = 1:4
    nexttile; r = result.regimes(k);
    plot(cos(t),sin(t),':','Color',[0.55 0.55 0.55]); hold on;
    plot(real(r.model.eigenvalues),imag(r.model.eigenvalues),'o','MarkerSize',7);
    plot(real(r.attractorModel.eigenvalues),imag(r.attractorModel.eigenvalues),'x','MarkerSize',8);
    if ~isempty(r.rootsOfUnity)
        plot(real(r.rootsOfUnity),imag(r.rootsOfUnity),'ks','MarkerSize',11);
    end
    axis equal; xlim([-1.2 1.2]); ylim([-1.2 1.2]); grid on;
    xlabel('Re(\lambda)'); ylabel('Im(\lambda)');
    title(sprintf('g=%.1f; transient rank %d, orbit rank %d',r.gain,r.model.rank,r.attractorModel.rank));
    if ~isempty(r.rootsOfUnity)
        legend('Unit circle','Transient enriched','Attractor only','Detected-period roots','Location','southoutside');
    else
        legend('Unit circle','Transient enriched','Attractor only','Location','southoutside');
    end
end
sgtitle('Finite EDMD spectra: values depend on data, basis and regularization');
saveProjectFigure(fig,cfg.resultsDir,'edmd_spectra'); close(fig);

fig = newFigure('Approximate Koopman eigenfunctions',[100 100 1100 800]);
tiledlayout(2,2,'TileSpacing','compact');
xGrid = linspace(-1,1,601).';
for k = 1:4
    nexttile; m = result.regimes(k).model;
    values = evaluateEigenfunctions(m,xGrid);
    chosen = find(abs(m.eigenvalues-1)>1e-7,3,'first');
    labels = cell(1,numel(chosen));
    for j = 1:numel(chosen)
        v = values(:,chosen(j));
        [~,idx] = max(abs(v));
        if abs(v(idx))>0, v = v/v(idx); end % fix arbitrary eigenvector scale/phase
        plot(xGrid,real(v),'LineWidth',1.2); hold on;
        labels{j} = sprintf('Re \\phi, \\lambda=%.3f%+.3fi',real(m.eigenvalues(chosen(j))),imag(m.eigenvalues(chosen(j))));
    end
    grid on; xlabel('Normalized contrast x'); ylabel('Normalized Re(\phi(x))');
    title(sprintf('g=%.1f; transient-enriched fit',gains(k)));
    legend(labels,'Location','best');
end
sgtitle('Dictionary eigenfunctions; extrapolation away from sampled states is unvalidated');
saveProjectFigure(fig,cfg.resultsDir,'edmd_eigenfunctions'); close(fig);

fig = newFigure('Lifted forecasts',[100 100 1100 800]);
tiledlayout(2,2,'TileSpacing','compact');
h = (0:settings.horizon).';
for k = 1:4
    nexttile; r = result.regimes(k);
    plot(h,r.truth(:,10),'k.-','LineWidth',1); hold on;
    plot(h,r.prediction(:,10),'LineWidth',1.3);
    plot(h,r.polynomialPrediction(:,10),'--','LineWidth',1);
    plot(h,r.linearPrediction(:,10),':','LineWidth',1.3);
    xlabel('Prediction horizon (iterations)'); ylabel('Contrast x'); grid on;
    title(sprintf('g=%.1f, held-out x_0=%.3f',gains(k),validationSeeds(10)));
    legend('Direct map','Chebyshev EDMD','Polynomial EDMD','Linear DMD','Location','best');
end
sgtitle('Psi(x_0) K^h reconstruction: no relifting, clipping, or state correction');
saveProjectFigure(fig,cfg.resultsDir,'edmd_predictions'); close(fig);

fig = newFigure('Forecast horizon errors',[100 100 1100 800]);
tiledlayout(2,2,'TileSpacing','compact');
for k = 1:4
    nexttile; r = result.regimes(k);
    semilogy(h(2:end),max(r.rmse(2:end),eps),'LineWidth',1.4); hold on;
    semilogy(h(2:end),max(r.polynomialRMSE(2:end),eps),'--','LineWidth',1.3);
    semilogy(h(2:end),max(r.linearRMSE(2:end),eps),':','LineWidth',1.3);
    xlabel('Prediction horizon (iterations)'); ylabel('Validation RMSE'); grid on;
    title(sprintf('g=%.1f; %d independent validation seeds',gains(k),numel(validationSeeds)));
    legend('Chebyshev EDMD','Polynomial EDMD','Linear DMD','Location','best');
end
saveProjectFigure(fig,cfg.resultsDir,'edmd_horizon_errors'); close(fig);

% Sensitivity is reported on fixed holdout data; it is not a tuning loop.
[X,Y] = trainingPairs(trainSeeds,2,settings.trainLength);
truth = directForecast(validationSeeds,2,settings.horizon);
degrees = [1 2 4 8 12 20 30];
degreeRMSE = zeros(settings.horizon,numel(degrees));
condition = zeros(numel(degrees),2); ranks = zeros(numel(degrees),2);
for j = 1:numel(degrees)
    o = opts; o.degree = degrees(j);
    m = fitEDMD(X,Y,o);
    p = predictEDMD(m,validationSeeds,settings.horizon);
    degreeRMSE(:,j) = sqrt(mean((p(2:end,:)-truth(2:end,:)).^2,2));
    condition(j,1) = m.conditionNumber; ranks(j,1) = m.rank;
    o.dictionary = 'polynomial'; m = fitEDMD(X,Y,o);
    condition(j,2) = m.conditionNumber; ranks(j,2) = m.rank;
end
sampleCounts = unique(min(numel(X),[64 128 256 512 1024 numel(X)]));
ridges = [0 1e-12 1e-9 1e-6 1e-3 1e-1];
sampleRMSE = zeros(numel(sampleCounts),numel(ridges));
pairOrder = randperm(numel(X));
for j = 1:numel(sampleCounts)
    indices = pairOrder(1:sampleCounts(j));
    for l = 1:numel(ridges)
        o = opts; o.ridge = ridges(l);
        m = fitEDMD(X(indices),Y(indices),o);
        p = predictEDMD(m,validationSeeds,settings.horizon);
        error = p(2:min(21,end),:)-truth(2:min(21,end),:);
        sampleRMSE(j,l) = sqrt(mean(error(:).^2));
    end
end
result.sensitivity = struct('gain',2,'degrees',degrees,'degreeRMSE',degreeRMSE, ...
    'conditionNumbers',condition,'ranks',ranks,'sampleCounts',sampleCounts, ...
    'ridges',ridges,'sampleRegularizationRMSE',sampleRMSE);
fig = newFigure('EDMD sensitivity',[100 100 1250 440]);
tiledlayout(1,3,'TileSpacing','compact');
nexttile; imagesc(1:numel(degrees),1:settings.horizon,log10(max(degreeRMSE,eps)));
axis xy; xticks(1:numel(degrees)); xticklabels(string(degrees)); colorbar;
xlabel('Chebyshev degree'); ylabel('Prediction horizon'); title('log_{10}(validation RMSE), g=2');
nexttile; semilogy(degrees,condition(:,1),'o-','LineWidth',1.3); hold on;
semilogy(degrees,condition(:,2),'s--','LineWidth',1.3); grid on;
xlabel('Dictionary degree'); ylabel('Condition number of training dictionary');
title('Conditioning (Inf retained in saved data)'); legend('Chebyshev','Polynomial','Location','northwest');
nexttile; imagesc(1:numel(ridges),1:numel(sampleCounts),log10(max(sampleRMSE,eps)));
axis xy; colorbar; xticks(1:numel(ridges)); xticklabels(string(ridges)); xtickangle(45);
yticks(1:numel(sampleCounts)); yticklabels(string(sampleCounts));
xlabel('Ridge \lambda (mean-square objective)'); ylabel('Training snapshot pairs');
title('log_{10}(RMSE), horizons 1:20');
saveProjectFigure(fig,cfg.resultsDir,'edmd_sensitivity'); close(fig);

result.interpretation = ['A finite EDMD matrix estimates a data-weighted projection. ', ...
    'Periodic orbit data have low rank; transient enrichment changes both rank and weighting. ', ...
    'Chaotic eigenvalues are not evidence of isolated true Koopman eigenvalues. ', ...
    'Chaotic deterministic trajectories lose pointwise predictability with horizon.'];
save(fullfile(cfg.resultsDir,'edmd_study.mat'),'result','-v7');
end

function [X,Y] = trainingPairs(seeds,g,nSteps)
X = zeros(nSteps*numel(seeds),1); Y = X;
for j = 1:numel(seeds)
    x = simulateCosineMap(seeds(j),g,0,0,nSteps+1);
    rows = (j-1)*nSteps+(1:nSteps);
    X(rows) = x(1:end-1); Y(rows) = x(2:end);
end
end

function truth = directForecast(seeds,g,horizon)
truth = zeros(horizon+1,numel(seeds)); truth(1,:) = seeds;
for h = 1:horizon, truth(h+1,:) = cos(g*truth(h,:)); end
end

function p = detectPeriod(x,maxPeriod,tol)
x = x(end-min(numel(x),1024)+1:end); p = 0;
for candidate = 1:maxPeriod
    if numel(x) >= 8*candidate && max(abs(x(1:end-candidate)-x(candidate+1:end))) < tol
        p = candidate; return;
    end
end
end

function fig = newFigure(name,position)
fig = figure('Name',name,'Color','w','Visible','off','Position',position);
end
