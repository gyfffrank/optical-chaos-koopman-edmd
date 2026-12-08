function result = run_lab_analysis(cfg, runNames, outName)
%RUN_LAB_ANALYSIS Analyse measured feedback loops saved by run_lab_feedback.
%   run_lab_analysis()                         % lab_runs/fA and fB -> results/lab_run_1
%   run_lab_analysis(cfg,{'fA','fB'},'lab_run_1')
% Reads only: measured_feedback_g*.mat and measured_calibration_after.mat of
% each run folder; these measurement files are not kept in the repository, and
% the script stops if they are missing. Writes figures, lab_analysis.mat and lab_analysis_summary.txt
% under results/<outName>. No hardware is touched.
%
% In the loop the next phase is computed from the measured x_n, so the pair
% (x_n, x_n+1) is an exact sample of the bench map plus the noise of one frame:
%   r_n = x_(n+1) - cos(b + g x_n)
% holds one frame of measurement noise and whatever A, B, delta moved since
% the phase scan. Three parts follow: the map and the bifurcation picture, the
% drift and noise budget, and EDMD fitted to the measured series.
if nargin < 1 || isempty(cfg), cfg = setupProject(); end
if nargin < 2 || isempty(runNames), runNames = {'fA','fB'}; end
if nargin < 3 || isempty(outName), outName = 'lab_run_1'; end
rng(451,'twister');
outDir = fullfile(cfg.resultsDir,outName);
if ~isfolder(outDir), mkdir(outDir); end
fid = fopen(fullfile(outDir,'lab_analysis_summary.txt'),'w');
closeFile = onCleanup(@() fclose(fid));

[loops,scans] = loadRuns(cfg,runNames);
nL = numel(loops);
t0 = scans(1).time;
emit(fid,'Lab analysis of %s: %d loops, %d phase scans\n\n',strjoin(runNames,', '),nL,numel(scans));

%% 1. Measured map against cos(b + g x)
emit(fid,'1. ONE-STEP MAP  r_n = x_(n+1) - cos(b + g x_n)\n');
emit(fid,'%5s %5s %9s %9s %9s | effective map x'' = cos(q) + a + b cos(q) - c sin(q)\n', ...
    'run','g','mean r','rms r','std fit');
for k = 1:nL
    L = loops(k);
    q = L.b + L.g*L.x(1:end-1);
    r = L.x(2:end) - cos(q);
    loops(k).q = q; loops(k).r = r;
    spread = std(cos(q));
    if spread > 0.2      % the orbit covers enough of the fringe to separate the three terms
        design = [ones(size(q)) cos(q) -sin(q)];
    else                 % fixed point: only the net offset at the operating point is measurable
        design = ones(size(q));
    end
    [coef,se,fitResidual] = leastSquares(design,r);
    if numel(coef) == 3 && max(se) > 0.01   % two tight clusters do not separate three terms
        [coef,se,fitResidual] = leastSquares(ones(size(q)),r);
    end
    loops(k).effective = coef; loops(k).effectiveSE = se;
    loops(k).fullEffective = numel(coef) == 3;
    loops(k).noise = fitResidual; loops(k).noiseStd = std(fitResidual);
    emit(fid,'%5s %5.2f %+9.4f %9.4f %9.4f | ',L.run,L.g,mean(r),sqrt(mean(r.^2)),std(fitResidual));
    if numel(coef) == 3
        emit(fid,'a=%+.4f(%.4f) b=%+.4f(%.4f) c=%+.4f(%.4f)\n',coef(1),se(1),coef(2),se(2),coef(3),se(3));
    else
        emit(fid,'offset=%+.4f(%.4f) only\n',coef(1),se(1));
    end
end
sigma = sqrt(mean(arrayfun(@(L) L.noiseStd^2,loops)));
emit(fid,'Pooled single-frame noise in x: %.4f\n\n',sigma);

fig = newFigure('Measured return maps',[60 60 1500 760]);
tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for k = 1:nL
    nexttile; L = loops(k);
    xx = linspace(-1.15,1.15,400).';
    plot(L.x(1:end-1),L.x(2:end),'.','MarkerSize',5,'Color',[0.2 0.45 0.75]); hold on
    plot(xx,cos(L.b+L.g*xx),'k-','LineWidth',1.1);
    plot(xx,effectiveMap(L,xx),'r--','LineWidth',1.0);
    axis([-1.15 1.15 -1.15 1.15]); axis square; grid on
    xlabel('x_n'); ylabel('x_{n+1}');
    title(sprintf('g = %.1f: rms residual %.3f',L.g,sqrt(mean(L.r.^2))));
    if k == 1, legend('Measured pairs','cos(g x)','Fitted bench map','Location','southwest'); end
end
nexttile;
allNoise = vertcat(loops.noise);
histogram(allNoise,60,'Normalization','pdf','FaceColor',[0.2 0.45 0.75],'EdgeColor','none'); hold on
zz = linspace(-0.25,0.25,300);
plot(zz,exp(-zz.^2/(2*sigma^2))/(sigma*sqrt(2*pi)),'k-','LineWidth',1.1);
xlabel('One-step residual after the fitted map'); ylabel('Density'); grid on
title(sprintf('All loops: \\sigma = %.3f',sigma)); legend('Measured','Gaussian','Location','northeast');
sgtitle('Measured return maps: every pair (x_n, x_{n+1}) of each 1000-step loop');
finishFigure(fig,outDir,'lab_return_maps'); close(fig);

%% 2. Time series and the bifurcation picture
fig = newFigure('Measured series',[60 60 1500 760]);
tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
nShow = 80;
for k = 1:nL
    nexttile; L = loops(k);
    ideal = zeros(nShow,1); ideal(1) = L.x(1);
    for n = 2:nShow, ideal(n) = cos(L.b+L.g*ideal(n-1)); end
    plot(1:nShow,ideal,'-','Color',[0.6 0.6 0.6],'LineWidth',1.0); hold on
    plot(1:nShow,L.x(1:nShow),'.-','MarkerSize',9,'Color',[0.2 0.45 0.75]);
    ylim([-1.2 1.2]); xlim([1 nShow]); grid on; xlabel('Iteration n'); ylabel('x_n');
    title(sprintf('g = %.1f',L.g));
    if k == 1, legend('Ideal map from the measured x_1','Measured','Location','south'); end
end
nexttile;
k14 = find(abs([loops.g]-1.4) < 1e-9,1);
if ~isempty(k14)
    plot(loops(k14).x,'.','MarkerSize',5,'Color',[0.2 0.45 0.75]); grid on
    xlabel('Iteration n'); ylabel('x_n'); ylim([-0.2 1.2]);
    title('g = 1.4, all 1000 iterations');
end
sgtitle('First 80 iterations of each loop; the ideal trajectory starts from the same first point');
finishFigure(fig,outDir,'lab_time_series'); close(fig);

skip = 100;
sweepG = linspace(0,3,1201).';
idealStates = sweepMap(sweepG,0,0,1500,160);
noisyStates = sweepMap(sweepG,0,sigma,300,160);
fig = newFigure('Bifurcation picture',[60 60 1300 640]);
plot(repmat(sweepG,1,size(noisyStates,2)),noisyStates,'.','MarkerSize',1,'Color',[0.96 0.78 0.55]); hold on
plot(repmat(sweepG,1,size(idealStates,2)),idealStates,'.','MarkerSize',1,'Color',[0.35 0.35 0.35]);
for k = 1:nL
    L = loops(k); xs = L.x(skip+1:end);
    jitter = 0.022*(rand(size(xs))-0.5);
    plot(L.g+jitter,xs,'.','MarkerSize',4,'Color',[0.1 0.3 0.7]);
end
h1 = plot(nan,nan,'.','MarkerSize',14,'Color',[0.35 0.35 0.35]);
h2 = plot(nan,nan,'.','MarkerSize',14,'Color',[0.96 0.78 0.55]);
h3 = plot(nan,nan,'.','MarkerSize',14,'Color',[0.1 0.3 0.7]);
threshold = findBifurcation();
xline(threshold.g,'r--','First flip','LabelVerticalAlignment','bottom','HandleVisibility','off');
legend([h1 h2 h3],{'Ideal map',sprintf('Ideal map with noise \\sigma = %.3f each step',sigma), ...
    'Measured, iterations 101 to 1000'},'Location','southwest');
xlabel('Feedback gain g (rad)'); ylabel('x_n'); axis([0 3 -1.25 1.25]); grid on
title('Measured loop states on the bifurcation diagram of x \rightarrow cos(g x)');
finishFigure(fig,outDir,'lab_bifurcation'); close(fig);

emit(fid,'2. ORBIT STRUCTURE, iterations %d to end. Noisy model: ideal map + N(0,%.3f) each step, 200 runs\n',skip+1,sigma);
emit(fid,'%5s | %-24s | %8s %8s | %7s %7s %7s | %7s %7s %7s | %8s\n','g','ideal attractor', ...
    'std meas','std sim','ac1 m','ac2 m','ac4 m','ac1 s','ac2 s','ac4 s','lyap id');
for k = 1:nL
    L = loops(k); xs = L.x(skip+1:end);
    orbit = simulateCosineMap(0.317,L.g,L.b,6000,2048);
    d = diagnoseOrbit(orbit,L.g,L.b,64,1e-8);
    if d.period > 0
        label = sprintf('period %d',d.period);
    else
        label = sprintf('no period <= 64, lyap %+.2f',d.lyapunov);
    end
    sim = noisyRuns(L.g,L.b,sigma,L.x(1),numel(L.x),200);
    sim = sim(skip+1:end,:);
    acM = [autoCorr(xs,1) autoCorr(xs,2) autoCorr(xs,4)];
    acS = [mean(autoCorrColumns(sim,1)) mean(autoCorrColumns(sim,2)) mean(autoCorrColumns(sim,4))];
    loops(k).idealPeriod = d.period; loops(k).idealLyapunov = d.lyapunov; loops(k).idealOrbit = d.orbit;
    loops(k).acMeasured = acM; loops(k).acNoisyModel = acS;
    loops(k).stdMeasured = std(xs); loops(k).stdNoisyModel = mean(std(sim));
    emit(fid,'%5.2f | %-24s | %8.3f %8.3f | %+7.3f %+7.3f %+7.3f | %+7.3f %+7.3f %+7.3f | %+8.3f\n', ...
        L.g,label,std(xs),mean(std(sim)),acM,acS,d.lyapunov);
    if d.period == 2
        slipsMeasured = phaseSlips(L.x(skip+1:end));
        slipsModel = zeros(1,size(sim,2));
        for j = 1:size(sim,2), slipsModel(j) = phaseSlips(sim(:,j)); end
        loops(k).phaseSlips = slipsMeasured; loops(k).phaseSlipsModel = mean(slipsModel);
        emit(fid,'      period-2 phase slips: measured %d, noisy model mean %.1f (range %d to %d)\n', ...
            slipsMeasured,mean(slipsModel),min(slipsModel),max(slipsModel));
    end
end
emit(fid,'\n');

%% 3. Drift between the phase scans
emit(fid,'3. PHASE SCANS (standard errors from the scatter of the single frames)\n');
emit(fid,'%4s %8s %10s %8s %10s %8s %9s %8s %8s %8s\n','run','min','A','seA','B','seB','delta','seDelta','vis','noise x');
for k = 1:numel(scans)
    s = scans(k);
    emit(fid,'%4s %8.1f %10.0f %8.0f %10.0f %8.0f %9.4f %8.4f %8.3f %8.4f\n',s.run,(s.time-t0)/60, ...
        s.A,s.seA,s.B,s.seB,s.delta,s.seDelta,s.B/s.A,s.repeatNoise);
end
emit(fid,'\nDRIFT PER LOOP. Predicted = half of the change between the scan before and the scan after the loop.\n');
emit(fid,'a = dA/B, b = dB/B, c = d(delta) in rad. "offset" is the mean residual over the orbit actually visited.\n');
emit(fid,'%5s | %9s %9s %9s | %9s %9s %9s | %9s %9s | %9s %9s\n','g','a pred','b pred','c pred', ...
    'a fit','b fit','c fit','offs pred','offs meas','2nd-1st p','2nd-1st m');
for k = 1:nL
    L = loops(k); before = scans(L.scanBefore); after = scans(L.scanAfter);
    full = [(after.A-before.A)/before.B, after.B/before.B-1, wrapPi(after.delta-before.delta)];
    shape = [ones(size(L.q)) cos(L.q) -sin(L.q)];
    offsetPredicted = mean(shape*(0.5*full.'));
    half = floor(numel(L.r)/2);
    stepPredicted = mean(shape(half+1:end,:)*(0.75*full.')) - mean(shape(1:half,:)*(0.25*full.'));
    stepMeasured = mean(L.r(half+1:end)) - mean(L.r(1:half));
    loops(k).driftFull = full; loops(k).offsetPredicted = offsetPredicted;
    loops(k).offsetMeasured = mean(L.r);
    loops(k).stepPredicted = stepPredicted; loops(k).stepMeasured = stepMeasured;
    if L.fullEffective
        fitText = sprintf('%+9.4f %+9.4f %+9.4f',L.effective);
    else
        fitText = sprintf('%9s %9s %9s','-','-','-');
    end
    emit(fid,'%5.2f | %+9.4f %+9.4f %+9.4f | %s | %+9.4f %+9.4f | %+9.4f %+9.4f\n', ...
        L.g,0.5*full,fitText,offsetPredicted,mean(L.r),stepPredicted,stepMeasured);
end
emit(fid,'\n');

fig = newFigure('Drift',[60 60 1400 820]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
minutes = ([scans.time]-t0)/60;
A0 = scans(1).A; B0 = scans(1).B;
nexttile; hold on; shadeLoops(loops,t0,[-9 3]);
errorbar(minutes,100*([scans.A]/A0-1),100*[scans.seA]/A0,'o-','LineWidth',1.2,'MarkerFaceColor','auto');
errorbar(minutes,100*([scans.B]/B0-1),100*[scans.seB]/B0,'s-','LineWidth',1.2,'MarkerFaceColor','auto');
ylabel('Change since the first scan (%)'); xlabel('Minutes since the first scan'); grid on; ylim([-12 3]);
markRunChanges(scans,t0);
legend('Mean level A','Fringe amplitude B','Location','southwest'); title('Fitted A and B of every phase scan');
nexttile; hold on; shadeLoops(loops,t0,[0 0.35]);
errorbar(minutes,[scans.delta],[scans.seDelta],'d-','LineWidth',1.2,'MarkerFaceColor','auto','Color',[0.45 0.2 0.6]);
markRunChanges(scans,t0);
ylabel('\delta (rad)'); xlabel('Minutes since the first scan'); grid on; ylim([0 0.35]);
title('Fitted phase offset \delta of every phase scan');
nexttile([1 2]); hold on
block = 50;
for k = 1:nL
    L = loops(k); nBlocks = floor(numel(L.r)/block);
    rb = mean(reshape(L.r(1:nBlocks*block),block,nBlocks),1);
    tb = mean(reshape(L.time(2:nBlocks*block+1),block,nBlocks),1);
    shape = [ones(size(L.q)) cos(L.q) -sin(L.q)];
    fraction = ((1:numel(L.r)).'-0.5)/numel(L.r);
    predicted = (shape*L.driftFull.').*fraction;
    pb = mean(reshape(predicted(1:nBlocks*block),block,nBlocks),1);
    hm = plot((tb-t0)/60,rb,'o-','MarkerSize',4,'Color',[0.2 0.45 0.75],'MarkerFaceColor',[0.2 0.45 0.75]);
    hp = plot((tb-t0)/60,pb,'-','LineWidth',1.6,'Color',[0.85 0.33 0.1]);
    text((tb(1)-t0)/60,0.085,sprintf('g = %.1f',L.g),'FontSize',10);
end
yline(0,'k:'); grid on; ylim([-0.1 0.1]);
xlabel('Minutes since the first scan'); ylabel('Mean one-step residual');
legend([hm hp],{sprintf('Measured, blocks of %d iterations',block), ...
    'Expected if A, B, \delta moved linearly between the two scans'},'Location','southwest');
title('Residual of each loop against the drift implied by its two phase scans');
finishFigure(fig,outDir,'lab_drift'); close(fig);

%% 4. Noise
emit(fid,'4. NOISE\n');
qAll = []; nAll = []; ratioAll = [];
for k = 1:nL
    L = loops(k);
    if ~L.fullEffective, continue; end
    qAll = [qAll; L.q]; nAll = [nAll; L.noise]; %#ok<AGROW>
    ratioAll = [ratioAll; repmat(scans(L.scanBefore).A/scans(L.scanBefore).B,numel(L.q),1)]; %#ok<AGROW>
end
design = [ones(size(qAll)) sin(qAll).^2 (ratioAll+cos(qAll)).^2];
components = lsqnonneg(design,nAll.^2);
boot = zeros(3,400);
for j = 1:400
    pick = randi(numel(qAll),numel(qAll),1);
    boot(:,j) = lsqnonneg(design(pick,:),nAll(pick).^2);
end
componentLow = prctile(boot,2.5,2); componentHigh = prctile(boot,97.5,2);
names = {'constant (in x)','phase jitter (rad)','relative intensity'};
emit(fid,'Variance of the loop residual against fringe position, loops with a full map fit, %d frames:\n',numel(qAll));
emit(fid,'  var = s0^2 + sp^2 sin^2(q) + sm^2 (A/B + cos q)^2\n');
for j = 1:3
    emit(fid,'  %-20s %.4f   (95 %% bootstrap %.4f to %.4f)\n',names{j},sqrt(components(j)), ...
        sqrt(componentLow(j)),sqrt(componentHigh(j)));
end
phaseStep = 2*pi/196;
emit(fid,'  SLM phase step 2*pi/196 = %.4f rad: rounding error rms %.4f rad, at most %.4f in x\n', ...
    phaseStep,phaseStep/sqrt(12),phaseStep/sqrt(12));
emit(fid,'%5s %9s %9s %9s %12s %12s\n','g','std loop','scan rep','ac1 resid','block50/white','memory coef');
for k = 1:nL
    L = loops(k);
    nBlocks = floor(numel(L.noise)/50);
    blockStd = std(mean(reshape(L.noise(1:nBlocks*50),50,nBlocks),1));
    loops(k).residualAc1 = autoCorr(L.noise,1);
    loops(k).blockRatio = blockStd/(L.noiseStd/sqrt(50));
    % Memory of the pattern shown one step earlier: an unsettled SLM or a
    % stale frame would pull x_(n+1) toward cos(q_(n-1)).
    memory = NaN; memorySE = NaN;
    if L.fullEffective
        previous = cos(L.q(1:end-1)) - cos(L.q(2:end));
        [c,se] = leastSquares([ones(size(previous)) previous],L.noise(2:end));
        memory = c(2); memorySE = se(2);
    end
    loops(k).memory = memory; loops(k).memorySE = memorySE;
    emit(fid,'%5.2f %9.4f %9.4f %+9.3f %12.2f %+8.4f(%.4f)\n',L.g,L.noiseStd, ...
        scans(L.scanBefore).repeatNoise,loops(k).residualAc1,loops(k).blockRatio,memory,memorySE);
end
emit(fid,'\n');

fig = newFigure('Noise',[60 60 1400 430]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on
edges = linspace(0,2*pi,25); centers = edges(1:end-1)+diff(edges)/2;
qWrapped = mod(qAll,2*pi); binned = nan(size(centers)); counts = zeros(size(centers));
for j = 1:numel(centers)
    inBin = qWrapped >= edges(j) & qWrapped < edges(j+1);
    counts(j) = nnz(inBin);
    if counts(j) >= 30, binned(j) = sqrt(mean(nAll(inBin).^2)); end
end
qq = linspace(0,2*pi,300); ratio = mean(ratioAll);
model = sqrt(components(1)+components(2)*sin(qq).^2+components(3)*(ratio+cos(qq)).^2);
plot(centers,binned,'o','MarkerFaceColor',[0.2 0.45 0.75],'Color',[0.2 0.45 0.75]);
plot(qq,model,'k-','LineWidth',1.2);
plot(qq,sqrt(components(2))*abs(sin(qq)),'--','LineWidth',1.0,'Color',[0.85 0.33 0.1]);
plot(qq,sqrt(components(3))*(ratio+cos(qq)),':','LineWidth',1.4,'Color',[0.47 0.67 0.19]);
xlim([0 2*pi]); ylim([0 0.13]); grid on; xlabel('Fringe phase q = g x_n (rad)');
legend('Measured, bins with 30+ frames','Three-term fit','Phase jitter part','Intensity part','Location','north');
title('Residual rms in x against position on the fringe');
nexttile; hold on
bar(1:nL,[[loops.noiseStd].' arrayfun(@(L) scans(L.scanBefore).repeatNoise,loops).']);
xticks(1:nL); xticklabels(arrayfun(@(L) sprintf('%.1f',L.g),loops,'UniformOutput',false));
xlabel('Feedback gain g'); grid on; ylim([0 0.085]);
legend('Loop residual, one frame per pattern','Phase scan, repeats of one pattern','Location','north');
title('Noise in x (std): loop and scan repeats');
nexttile; hold on
lags = 1:20;
for k = 1:nL
    plot(lags,arrayfun(@(l) autoCorr(loops(k).noise,l),lags),'.-','DisplayName',sprintf('g = %.1f',loops(k).g));
end
bound = 2/sqrt(numel(loops(1).noise));
yline(bound,'k:','HandleVisibility','off'); yline(-bound,'k:','HandleVisibility','off');
xlabel('Lag (iterations)'); grid on; ylim([-0.2 0.6]);
legend('Location','northeast'); title('Autocorrelation of the residual (dotted: \pm2/\surdN)');
finishFigure(fig,outDir,'lab_noise'); close(fig);

%% 5. EDMD on the measured series
settings = struct('degree',12,'ridge',1e-10,'trainLength',80,'trainTrajectories',24);
if isfield(cfg,'edmd')
    names = fieldnames(settings);
    for j = 1:numel(names)
        if isfield(cfg.edmd,names{j}), settings.(names{j}) = cfg.edmd.(names{j}); end
    end
end
horizon = 20; nTrain = 700; lowDegree = 4;
degrees = [1 2 3 4 6 8 12 16 20];
opts = struct('dictionary','chebyshev','degree',settings.degree,'ridge',settings.ridge);
lowOpts = opts; lowOpts.degree = lowDegree;
idealSeeds = linspace(-0.97,0.97,settings.trainTrajectories);
emit(fid,'5. EDMD ON THE MEASURED SERIES. Train: pairs 1 to %d. Validation: starts %d to end-%d, horizon %d.\n', ...
    nTrain-1,nTrain+1,horizon,horizon);
emit(fid,'Chebyshev degree %d, ridge %.0e as in run_edmd_study; also degree %d and linear DMD.\n',settings.degree,settings.ridge,lowDegree);
emit(fid,'RMSE against the measured x_(n+h). "ideal map" iterates cos(g x) from the measured start.\n');
emit(fid,'%5s | %8s %8s %8s %8s %8s | %8s %8s %8s %8s %8s | %8s\n','g', ...
    'h1 d12','h1 d4','h1 DMD','h1 ideal','h1 idEDMD','h10 d12','h10 d4','h10 DMD','h10 ideal','h10 idEDMD','clim std');
for k = 1:nL
    L = loops(k); x = L.x;
    X = x(1:nTrain-1); Y = x(2:nTrain);
    starts = (nTrain+1:numel(x)-horizon).';
    truth = zeros(horizon+1,numel(starts));
    for h = 0:horizon, truth(h+1,:) = x(starts+h).'; end
    e = struct();
    e.model = fitEDMD(X,Y,opts);
    e.lowModel = fitEDMD(X,Y,lowOpts);
    e.linear = fitEDMD(X-mean(X),Y-mean(X),struct('dictionary','linear','degree',1,'ridge',0));
    [Xi,Yi] = idealPairs(idealSeeds,L.g,L.b,settings.trainLength);
    e.idealModel = fitEDMD(Xi,Yi,opts);
    direct = zeros(horizon+1,numel(starts)); direct(1,:) = x(starts).';
    for h = 1:horizon, direct(h+1,:) = cos(L.b+L.g*direct(h,:)); end
    rmse = @(p) sqrt(mean((p-truth).^2,2));
    e.rmse = rmse(predictEDMD(e.model,x(starts),horizon));
    e.lowRMSE = rmse(predictEDMD(e.lowModel,x(starts),horizon));
    e.linearRMSE = rmse(predictEDMD(e.linear,x(starts)-mean(X),horizon)+mean(X));
    e.idealModelRMSE = rmse(predictEDMD(e.idealModel,x(starts),horizon));
    e.directRMSE = rmse(direct);
    e.climatology = sqrt(mean((truth(:)-mean(X)).^2));
    e.degreeRMSE = zeros(numel(degrees),2);
    for j = 1:numel(degrees)
        o = opts; o.degree = degrees(j);
        p = predictEDMD(fitEDMD(X,Y,o),x(starts),horizon);
        err = rmse(p);
        e.degreeRMSE(j,:) = [err(2) sqrt(mean(err(2:11).^2))];
    end
    % Leading eigenvalue of a noisy linear fixed point is the multiplier.
    e.expected = [];
    if L.idealPeriod == 1
        e.expected = cosineMapDerivative(L.idealOrbit,L.g,L.b).^(1:3).';
    elseif L.idealPeriod > 1
        e.expected = exp(2i*pi*(0:L.idealPeriod-1)'/L.idealPeriod);
    end
    detrended = x(skip+1:end) - movmean(x(skip+1:end),101);
    e.lag1 = autoCorr(x(skip+1:end),1); e.lag1Detrended = autoCorr(detrended,1);
    loops(k).edmd = e;
    emit(fid,'%5.2f | %8.4f %8.4f %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f %8.4f %8.4f | %8.4f\n',L.g, ...
        e.rmse(2),e.lowRMSE(2),e.linearRMSE(2),e.directRMSE(2),e.idealModelRMSE(2), ...
        e.rmse(11),e.lowRMSE(11),e.linearRMSE(11),e.directRMSE(11),e.idealModelRMSE(11),e.climatology);
end
emit(fid,'\nLeading eigenvalues other than 1 (largest modulus first)\n');
for k = 1:nL
    L = loops(k); e = L.edmd;
    emit(fid,'g=%.2f  measured d%d: %s\n        measured d%d:  %s\n        linear DMD:   %s\n        ideal-data d%d: %s\n', ...
        L.g,settings.degree,leading(e.model.eigenvalues,4),lowDegree,leading(e.lowModel.eigenvalues,4), ...
        leading(e.linear.eigenvalues,1),settings.degree,leading(e.idealModel.eigenvalues,4));
    if L.idealPeriod == 1
        emit(fid,'        ideal fixed-point multiplier %+.4f; lag-1 autocorrelation %+.4f, after removing a 101-point mean %+.4f\n', ...
            real(e.expected(1)),e.lag1,e.lag1Detrended);
    elseif L.idealPeriod > 1
        emit(fid,'        ideal period %d: roots of unity expected for noise-free data\n',L.idealPeriod);
    end
    emit(fid,'        rank %d/%d, condition %.3g, training one-step RMSE %.4f\n',e.model.rank, ...
        e.model.nObservables,e.model.conditionNumber,e.model.stateTrainingRMSE);
end

fig = newFigure('EDMD spectra of measured data',[60 60 1500 800]);
tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
circle = linspace(0,2*pi,300);
for k = 1:nL
    nexttile; L = loops(k); e = L.edmd;
    plot(cos(circle),sin(circle),':','Color',[0.55 0.55 0.55]); hold on
    plot(real(e.idealModel.eigenvalues),imag(e.idealModel.eigenvalues),'x','MarkerSize',7,'Color',[0.6 0.6 0.6]);
    plot(real(e.model.eigenvalues),imag(e.model.eigenvalues),'o','MarkerSize',6,'Color',[0.2 0.45 0.75]);
    plot(real(e.lowModel.eigenvalues),imag(e.lowModel.eigenvalues),'^','MarkerSize',6, ...
        'Color',[0.85 0.33 0.1],'MarkerFaceColor',[0.85 0.33 0.1]);
    if ~isempty(e.expected)
        plot(real(e.expected),imag(e.expected),'ks','MarkerSize',11);
    end
    axis equal; xlim([-1.25 1.25]); ylim([-1.25 1.25]); grid on
    xlabel('Re(\lambda)'); ylabel('Im(\lambda)');
    if L.idealPeriod == 1, note = 'squares: multiplier powers';
    elseif L.idealPeriod > 1, note = sprintf('squares: period-%d roots',L.idealPeriod);
    else, note = 'ideal map chaotic'; end
    title(sprintf('g = %.1f; %s',L.g,note));
end
nexttile; hold on; axis off
plot(nan,nan,'x','MarkerSize',7,'Color',[0.6 0.6 0.6]);
plot(nan,nan,'o','MarkerSize',6,'Color',[0.2 0.45 0.75]);
plot(nan,nan,'^','MarkerSize',6,'Color',[0.85 0.33 0.1],'MarkerFaceColor',[0.85 0.33 0.1]);
plot(nan,nan,'ks','MarkerSize',11);
legend(sprintf('Ideal-map data, degree %d',settings.degree),sprintf('Measured data, degree %d',settings.degree), ...
    sprintf('Measured data, degree %d',lowDegree),'Expected for the noise-free ideal map','Location','west');
sgtitle('EDMD eigenvalues from the measured loops (first 700 iterations of each)');
finishFigure(fig,outDir,'lab_edmd_spectra'); close(fig);

fig = newFigure('EDMD forecasts of measured data',[60 60 1500 800]);
tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
h = (1:horizon).';
for k = 1:nL
    nexttile; L = loops(k); e = L.edmd;
    semilogy(h,e.directRMSE(2:end),'k.-','LineWidth',1.0); hold on
    semilogy(h,e.idealModelRMSE(2:end),'-','LineWidth',1.0,'Color',[0.6 0.6 0.6]);
    semilogy(h,e.rmse(2:end),'-','LineWidth',1.4,'Color',[0.2 0.45 0.75]);
    semilogy(h,e.lowRMSE(2:end),'--','LineWidth',1.4,'Color',[0.85 0.33 0.1]);
    semilogy(h,e.linearRMSE(2:end),':','LineWidth',1.6,'Color',[0.47 0.67 0.19]);
    yline(L.noiseStd,'k:','HandleVisibility','off'); yline(e.climatology,'k--','HandleVisibility','off');
    ylim([0.03 3]); xlim([1 horizon]); grid on
    xlabel('Horizon h (iterations)'); ylabel('RMSE against measured x_{n+h}');
    title(sprintf('g = %.1f',L.g));
end
nexttile; hold on; axis off
plot(nan,nan,'k.-','LineWidth',1.0);
plot(nan,nan,'-','LineWidth',1.0,'Color',[0.6 0.6 0.6]);
plot(nan,nan,'-','LineWidth',1.4,'Color',[0.2 0.45 0.75]);
plot(nan,nan,'--','LineWidth',1.4,'Color',[0.85 0.33 0.1]);
plot(nan,nan,':','LineWidth',1.6,'Color',[0.47 0.67 0.19]);
plot(nan,nan,'k:'); plot(nan,nan,'k--');
legend('Ideal map iterated from the measured start',sprintf('EDMD fitted to ideal-map data, degree %d',settings.degree), ...
    sprintf('EDMD fitted to measured data, degree %d',settings.degree), ...
    sprintf('EDMD fitted to measured data, degree %d',lowDegree),'Linear DMD on measured data', ...
    'Single-frame noise','Spread of the held-out data about the training mean','Location','west');
sgtitle('Forecasts of the last 300 measured iterations from models fitted to the first 700');
finishFigure(fig,outDir,'lab_edmd_forecast'); close(fig);

fig = newFigure('EDMD degree sensitivity on measured data',[60 60 1100 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
labels = {'Horizon 1','Horizons 1 to 10 (rms)'};
for column = 1:2
    nexttile; hold on
    for k = 1:nL
        plot(1:numel(degrees),loops(k).edmd.degreeRMSE(:,column),'o-','LineWidth',1.1, ...
            'DisplayName',sprintf('g = %.1f',loops(k).g));
    end
    set(gca,'YScale','log'); xticks(1:numel(degrees)); xticklabels(string(degrees)); grid on
    xlabel('Chebyshev degree'); ylabel('Validation RMSE'); title(labels{column}); ylim([0.03 10]);
    if column == 2, legend('Location','northeast'); end
end
finishFigure(fig,outDir,'lab_edmd_degree'); close(fig);

result = struct('runs',{runNames},'loops',loops,'scans',scans,'sigma',sigma, ...
    'noiseComponents',struct('names',{names},'std',sqrt(components),'low',sqrt(componentLow),'high',sqrt(componentHigh)), ...
    'edmdSettings',settings,'degrees',degrees,'horizon',horizon,'nTrain',nTrain);
save(fullfile(outDir,'lab_analysis.mat'),'result','-v7');
fprintf('Lab analysis written to %s\n',outDir);
end

function [loops,scans] = loadRuns(cfg,runNames)
loops = []; scans = [];
for r = 1:numel(runNames)
    folder = fullfile(cfg.root,'lab_runs',runNames{r});
    files = dir(fullfile(folder,'measured_feedback_g*.mat'));
    if isempty(files), error('OpticalChaos:LabAnalysis','No feedback logs in %s.',folder); end
    logs = cell(1,numel(files));
    for k = 1:numel(files)
        loaded = load(fullfile(folder,files(k).name),'log'); logs{k} = loaded.log;
    end
    [~,order] = sort(cellfun(@(l) min(l.timestamp),logs)); logs = logs(order);
    for k = 1:numel(logs)
        l = logs{k};
        scans = [scans scanRecord(l.calibration,runNames{r})]; %#ok<AGROW>
        loop = struct('run',runNames{r},'g',l.g,'b',l.options.b,'x',double(l.x(:)), ...
            'signal',double(l.signal(:)),'time',double(l.timestamp(:)), ...
            'discarded',sum(double(l.discarded)),'saturated',sum(double(l.saturated)), ...
            'scanBefore',numel(scans),'scanAfter',numel(scans)+1);
        loops = [loops loop]; %#ok<AGROW>
    end
    afterFile = fullfile(folder,'measured_calibration_after.mat');
    if ~isfile(afterFile), error('OpticalChaos:LabAnalysis','%s is missing.',afterFile); end
    loaded = load(afterFile,'after');
    scans = [scans scanRecord(loaded.after,runNames{r})]; %#ok<AGROW>
end
end

function s = scanRecord(calibration,runName)
% Refit with every single frame, so the standard errors come from the data.
repeats = double(calibration.signalRepeats);
theta = repmat(calibration.theta(:),1,size(repeats,2));
[coef,~,residual] = leastSquares([ones(numel(theta),1) cos(theta(:)) sin(theta(:))],repeats(:));
B = hypot(coef(2),coef(3)); n = numel(theta);
noise = std(residual);
stamp = posixtime(datetime(calibration.createdUtc,'InputFormat','dd-MMM-yyyy HH:mm:ss','TimeZone','UTC'));
s = struct('run',runName,'time',stamp,'A',calibration.A,'B',calibration.B,'delta',calibration.delta, ...
    'seA',noise/sqrt(n),'seB',noise*sqrt(2/n),'seDelta',noise*sqrt(2/n)/B, ...
    'relativeResidual',calibration.relativeResidual, ...
    'repeatNoise',sqrt(mean(var(repeats,0,2)))/calibration.B,'frames',n);
end

function [coef,se,residual] = leastSquares(design,y)
coef = design\y; residual = y-design*coef;
dof = max(numel(y)-size(design,2),1);
covariance = (residual.'*residual/dof)*inv(design.'*design); %#ok<MINV>
se = sqrt(diag(covariance));
end

function y = effectiveMap(L,x)
q = L.b+L.g*x;
if L.fullEffective
    y = cos(q)+L.effective(1)+L.effective(2)*cos(q)-L.effective(3)*sin(q);
else
    y = cos(q)+L.effective(1);
end
end

function states = sweepMap(g,b,sigma,nTransient,nKeep)
state = 0.3*ones(size(g));
for n = 1:nTransient, state = cos(b+g.*state)+sigma*randn(size(g)); end
states = zeros(numel(g),nKeep);
for n = 1:nKeep
    state = cos(b+g.*state)+sigma*randn(size(g)); states(:,n) = state;
end
end

function x = noisyRuns(g,b,sigma,x1,nSteps,nRuns)
x = zeros(nSteps,nRuns); x(1,:) = x1;
for n = 2:nSteps, x(n,:) = cos(b+g*x(n-1,:))+sigma*randn(1,nRuns); end
end

function c = autoCorr(x,lag)
x = x(:)-mean(x);
c = sum(x(1:end-lag).*x(1+lag:end))/sum(x.^2);
end

function c = autoCorrColumns(x,lag)
c = zeros(1,size(x,2));
for j = 1:size(x,2), c(j) = autoCorr(x(:,j),lag); end
end

function count = phaseSlips(x)
% Sign changes of the smoothed period-2 phase (-1)^n (x_n - centre).
x = x(:); n = (1:numel(x)).';
centre = (prctile(x,90)+prctile(x,10))/2;
phase = movmean((-1).^n.*(x-centre),15);
phase = sign(phase(8:end-7)); phase(phase==0) = [];
count = nnz(diff(phase) ~= 0);
end

function d = wrapPi(d)
d = angle(exp(1i*d));
end

function [X,Y] = idealPairs(seeds,g,b,nSteps)
X = zeros(nSteps*numel(seeds),1); Y = X;
for j = 1:numel(seeds)
    x = simulateCosineMap(seeds(j),g,b,0,nSteps+1);
    rows = (j-1)*nSteps+(1:nSteps);
    X(rows) = x(1:end-1); Y(rows) = x(2:end);
end
end

function text = leading(values,count)
values = values(abs(values-1) > 1e-6);
[~,order] = sort(abs(values),'descend'); values = values(order);
values = values(1:min(count,numel(values)));
parts = cell(1,numel(values));
for j = 1:numel(values)
    if abs(imag(values(j))) < 1e-9
        parts{j} = sprintf('%+.3f',real(values(j)));
    else
        parts{j} = sprintf('%+.3f%+.3fi',real(values(j)),imag(values(j)));
    end
end
text = strjoin(parts,'  ');
end

function shadeLoops(loops,t0,limits)
for k = 1:numel(loops)
    t = ([loops(k).time(1) loops(k).time(end)]-t0)/60;
    patch([t(1) t(2) t(2) t(1)],[limits(1) limits(1) limits(2) limits(2)],[0.93 0.93 0.93], ...
        'EdgeColor','none','HandleVisibility','off');
    text(mean(t),limits(2),sprintf('g=%.1f',loops(k).g),'HorizontalAlignment','center', ...
        'VerticalAlignment','top','FontSize',9);
end
end

function markRunChanges(scans,t0)
% A new run folder starts from its own preview, so its ROI can differ.
for k = 2:numel(scans)
    if ~strcmp(scans(k).run,scans(k-1).run)
        xline(((scans(k).time+scans(k-1).time)/2-t0)/60,'k--',sprintf('run %s: new ROI',scans(k).run), ...
            'LabelVerticalAlignment','bottom','HandleVisibility','off');
    end
end
end

function finishFigure(fig,folder,name)
% Legend frames are sized wrongly without a display; text alone stays readable.
set(findall(fig,'Type','legend'),'Box','off');
saveProjectFigure(fig,folder,name);
end

function emit(fid,varargin)
fprintf(varargin{:}); fprintf(fid,varargin{:});
end

function fig = newFigure(name,position)
% Font size set before any legend exists, so saveProjectFigure does not resize text afterwards.
fig = figure('Name',name,'Color','w','Visible','off','Position',position, ...
    'DefaultAxesFontSize',11,'DefaultAxesLineWidth',1);
end
