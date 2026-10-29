function result = run_bifurcation_study(cfg)
%RUN_BIFURCATION_STUDY Gain/bias sweeps with independent initial conditions.
% Each parameter starts from each listed x0; continuation is not used.
% Period-window and coexistence detections are finite-grid candidates.
if nargin < 1, cfg = setupProject(); end
s = struct('gainPoints',2001,'transient',3000,'samples',2048, ...
    'savedSamples',256,'initialConditions',[0.123 -0.71 0.87], ...
    'biasPoints',1201,'biasGain',2.5,'b',0);
if isfield(cfg,'bifurcation')
    names = fieldnames(s);
    for j=1:numel(names)
        if isfield(cfg.bifurcation,names{j}), s.(names{j})=cfg.bifurcation.(names{j}); end
    end
end
if s.savedSamples > s.samples || s.savedSamples < 16
    error('OpticalChaos:InvalidSweep','Require 16 <= savedSamples <= samples.');
end
gains = linspace(0,4,s.gainPoints).';
biases = linspace(0,2*pi,s.biasPoints).';
gain = sweep(gains,s.b,s);
bias = sweep(s.biasGain,biases,s);
threshold = findBifurcation();
gain.parameter = gains;
bias.parameter = biases;
if s.b == 0, minimumWindowGain = threshold.g; else, minimumWindowGain = 0; end
gain.periodicWindowCandidates = windowCandidates(gains,gain.period,gain.lyapunov,minimumWindowGain);
% Different inferred periods can also reflect slow transients; retain as
% candidates for longer, targeted basin scans rather than assert coexistence.
gain.coexistenceCandidate = any(gain.period ~= gain.period(:,1),2);

fig = figure('Visible','off','Position',[100 100 1200 720]);
plotSweep(gains,gain.states,s.initialConditions);
if s.b == 0, xline(threshold.g,'r--','First flip','LineWidth',1.3,'HandleVisibility','off'); end
xlabel('Feedback gain g (rad)'); ylabel('Post-transient x_n');
title(sprintf('Cosine-map bifurcation diagram, b = %.3g; %d initial conditions',s.b,numel(s.initialConditions)));
xlim([0 4]); ylim([-1 1]); grid on;
saveProjectFigure(fig,cfg.resultsDir,'05_bifurcation_gain'); close(fig);

fig = figure('Visible','off','Position',[100 100 1200 600]); hold on;
for j = 1:numel(s.initialConditions)
    plot(gains,gain.lyapunov(:,j),'LineWidth',0.8, ...
        'DisplayName',sprintf('x_0 = %.3g',s.initialConditions(j)));
end
yline(0,'k--','HandleVisibility','off');
if s.b == 0, xline(threshold.g,'r:','First flip','HandleVisibility','off'); end
xlabel('Feedback gain g (rad)'); ylabel('\lambda (per feedback iteration)');
title('Ideal-map Lyapunov exponents; values below -4 omitted from display');
axis([0 4 -4 1.5]); legend('Location','southwest'); grid on;
saveProjectFigure(fig,cfg.resultsDir,'06_lyapunov_gain'); close(fig);

fig = figure('Visible','off','Position',[100 100 1200 900]);
tiledlayout(2,1,'TileSpacing','compact');
nexttile; plotSweep(biases,bias.states,s.initialConditions);
xlabel('Phase bias b (rad)'); ylabel('Post-transient x_n');
title(sprintf('Bias bifurcation diagram, g = %.3g',s.biasGain));
xlim([0 2*pi]); ylim([-1 1]); grid on;
nexttile; plot(biases,bias.lyapunov,'LineWidth',0.8);
yline(0,'k--'); xlabel('Phase bias b (rad)'); ylabel('\lambda (per iteration)');
axis([0 2*pi -4 1.5]); grid on;
saveProjectFigure(fig,cfg.resultsDir,'07_bifurcation_bias'); close(fig);

result = struct('settings',s,'gain',gain,'bias',bias,'threshold',threshold);
save(fullfile(cfg.resultsDir,'bifurcation_study.mat'),'result');
fprintf('Gain sweep: %d points, %d initial conditions; %d periodic-window intervals.\n', ...
    s.gainPoints,numel(s.initialConditions),height(gain.periodicWindowCandidates));
end

function data = sweep(g,b,s)
count = max(numel(g),numel(b));
g = g(:); b = b(:);
state = repmat(s.initialConditions(:).',count,1);
for n = 1:s.transient
    state = cos(b + g.*state);
end
states = zeros(count,s.savedSamples,numel(s.initialConditions));
logSum = zeros(size(state));
zeroDerivative = false(size(state));
for n = 1:s.samples
    derivative = abs(-g.*sin(b+g.*state));
    zeroDerivative = zeroDerivative | derivative == 0;
    logSum = logSum + log(max(derivative,realmin('double')));
    if n > s.samples-s.savedSamples
        states(:,n-(s.samples-s.savedSamples),:) = reshape(state,count,1,[]);
    end
    state = cos(b+g.*state);
end
lambda = logSum/s.samples;
lambda(zeroDerivative) = -Inf;
period = zeros(size(state));
maxPeriod = min(32,floor(s.savedSamples/8));
for p = 1:maxPeriod
    tail = states(:,end-8*p+1:end,:);
    residual = max(abs(tail(:,p+1:end,:)-tail(:,1:end-p,:)),[],2);
    residual = reshape(residual,count,[]);
    accepted = period == 0 & residual < 1e-8;
    period(accepted) = p;
end
data = struct('states',states,'lyapunov',lambda,'period',period, ...
    'periodTolerance',1e-8,'maxDetectedPeriod',maxPeriod);
end

function plotSweep(parameter,states,x0)
hold on; colors = lines(numel(x0));
for j = 1:numel(x0)
    plot(repmat(parameter,1,size(states,2)),states(:,:,j),'.', ...
        'Color',colors(j,:),'MarkerSize',1,'HandleVisibility','off');
    plot(NaN,NaN,'.','Color',colors(j,:),'MarkerSize',12, ...
        'DisplayName',sprintf('x_0 = %.3g',x0(j)));
end
legend('Location','southwest');
end

function candidates = windowCandidates(g,period,lambda,critical)
rows = zeros(0,5);
for j = 1:size(period,2)
    selected = period(:,j)>0 & lambda(:,j)<-1e-3 & g>critical;
    starts = find(diff([false;selected])==1);
    stops = find(diff([selected;false])==-1);
    for k = 1:numel(starts)
        range = starts(k):stops(k);
        % Search a small neighborhood on each side because finite grids can
        % include unresolved points close to window boundaries. This flag
        % distinguishes embedded-window candidates from the primary cascade.
        left = max(1,starts(k)-10):starts(k)-1;
        right = stops(k)+1:min(numel(g),stops(k)+10);
        bracketed = any(lambda(left,j)>1e-3) && any(lambda(right,j)>1e-3);
        rows(end+1,:) = [g(starts(k)) g(stops(k)) j min(period(range,j)) bracketed]; %#ok<AGROW>
    end
end
candidates = array2table(rows,'VariableNames', ...
    {'gainStart','gainEnd','initialConditionIndex','minimumDetectedPeriod','chaosOnBothSides'});
candidates.chaosOnBothSides = logical(candidates.chaosOnBothSides);
end
