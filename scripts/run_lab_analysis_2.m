function result = run_lab_analysis_2(cfg, runs, outName)
%RUN_LAB_ANALYSIS_2 Analysis of the short-trajectory lab runs (replicas, seeds, sweeps).
%   run_lab_analysis_2                      runs rA, eA, wA, wB under lab_runs
%   run_lab_analysis_2(cfg,runs,outName)    runs.replicas, runs.seeds (one name each),
%                                           runs.sweeps (cell of names); results/<outName>
% Reads the trajectories_g*.mat files of run_lab_trajectories. Writes five figures,
% lab2_analysis_summary.txt and lab2_analysis.mat to results/<outName>.
%   1 response    every applied phase against the next measured x; scans over time
%   2 replicas    spread between repeats of one start, against the noisy map
%   3 fixed point multiplier at the stable fixed point from the seed transients
%   4 sweep       measured bifurcation diagram against the ideal and the noisy map
%   5 EDMD        trained on some trajectories, tested on the others
% The model throughout is x_(n+1) = cos(b + g x_n) + sigma*noise, with the measured
% x_n fed back, so x_n is known exactly to the loop and the noise enters once a step.
if nargin < 1 || isempty(cfg), cfg = setupProject(); end
if nargin < 2 || isempty(runs)
    runs = struct('replicas','rA','seeds','eA','sweeps',{{'wA','wB'}});
end
if nargin < 3 || isempty(outName), outName = 'lab_run_2'; end
labDir = fullfile(cfg.root,'lab_runs');
outDir = fullfile(cfg.root,'results',outName);
if ~isfolder(outDir), mkdir(outDir); end
fid = fopen(fullfile(outDir,'lab2_analysis_summary.txt'),'w');
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
rng(451);
blue = [0 0.447 0.741]; red = [0.850 0.325 0.098]; gray = 0.55*[1 1 1]; green = [0.2 0.6 0.3];

rep = loadRun(labDir,runs.replicas);
seed = loadRun(labDir,runs.seeds);
sweep = struct('name',{},'files',{},'scans',{});
for k = 1:numel(runs.sweeps), sweep(k) = loadRun(labDir,runs.sweeps{k}); end
all = [rep seed sweep];
emit(fid,'LAB RUN 2: replicas %s, seeds %s, sweeps %s\n\n',runs.replicas,runs.seeds,strjoin(runs.sweeps,', '));

%% 1. Response and scans
emit(fid,'1. RESPONSE. Fit x = a + c cos(q) - s sin(q) to every (applied phase q, next measured x).\n');
emit(fid,'%4s %6s %6s | %8s %8s %8s | %8s %8s | %8s %8s\n','run','gains','pairs','a','c','s','amplitude','phase','rms res','s/step');
response = struct('name',{},'q',{},'x',{},'coef',{},'se',{},'rms',{},'stepTime',{});
for k = 1:numel(all)
    q = []; x = []; dt = [];
    for f = all(k).files
        [qf,xf] = appliedPairs(f.data); q = [q; qf(:)]; x = [x; xf(:)]; %#ok<AGROW>
        d = diff(f.data.timestamp,1,1); dt = [dt; d(:)]; %#ok<AGROW>
    end
    [coef,se,res] = leastSquares([ones(size(q)) cos(q) -sin(q)],x);
    response(k) = struct('name',all(k).name,'q',q,'x',x,'coef',coef,'se',se,'rms',std(res),'stepTime',median(dt));
    emit(fid,'%4s %6d %6d | %8.4f %8.4f %8.4f | %8.4f %8.4f | %8.4f %8.3f\n',all(k).name,numel(all(k).files), ...
        numel(q),coef(1),coef(2),coef(3),hypot(coef(2),coef(3)),atan2(coef(3),coef(2)),std(res),median(dt));
end
qAll = vertcat(response.q); xAll = vertcat(response.x);
[coefAll,seAll,resAll] = leastSquares([ones(size(qAll)) cos(qAll) -sin(qAll)],xAll);
sigmaAll = std(resAll);
emit(fid,'%4s %6s %6d | %8.4f %8.4f %8.4f | %8.4f %8.4f | %8.4f\n','all','',numel(qAll),coefAll(1),coefAll(2),coefAll(3), ...
    hypot(coefAll(2),coefAll(3)),atan2(coefAll(3),coefAll(2)),sigmaAll);
emit(fid,'standard errors of the pooled fit: a %.4f, c %.4f, s %.4f\n',seAll(1),seAll(2),seAll(3));
emit(fid,'residual against the ideal cos(q): mean %+.4f, rms %.4f; skewness %.2f, excess kurtosis %.2f\n', ...
    mean(xAll-cos(qAll)),std(xAll-cos(qAll)),skewness(resAll),kurtosis(resAll)-3);
emit(fid,'\nPhase scans (time in minutes from the first scan of the run):\n');
emit(fid,'%4s %5s %7s | %9s %9s %8s %7s %7s\n','run','scan','t(min)','A','B','delta','vis','res');
for k = 1:numel(all)
    s = all(k).scans;
    for j = 1:numel(s.t)
        emit(fid,'%4s %5s %7.1f | %9.1f %9.1f %8.4f %7.3f %7.3f\n',all(k).name,s.label{j},(s.t(j)-s.t(1))/60, ...
            s.A(j),s.B(j),s.delta(j),s.visibility(j),s.residual(j));
    end
end
perGain = struct('run',{},'g',{},'rms',{},'mean',{},'t',{});
for k = 1:numel(all)
    for f = all(k).files
        [qf,xf] = appliedPairs(f.data); r = xf(:)-cos(qf(:));
        perGain(end+1) = struct('run',all(k).name,'g',f.data.g,'rms',std(r),'mean',mean(r), ...
            't',min(f.data.timestamp(:))); %#ok<AGROW>
    end
end
emit(fid,'\nPer gain file, residual against cos(q): rms from %.4f to %.4f (median %.4f); mean from %+.4f to %+.4f (sd %.4f)\n', ...
    min([perGain.rms]),max([perGain.rms]),median([perGain.rms]),min([perGain.mean]),max([perGain.mean]),std([perGain.mean]));
% Is the noise of one step independent of the step before? Residuals of the long
% trajectories away from the fixed point, where the residual does not depend on a fitted slope.
lags = [1 2 3 4 6 8 12 16 24 32 48];
num = zeros(size(lags)); den = zeros(size(lags)); count = zeros(size(lags));
for k = 1:numel(sweep)
    for f = sweep(k).files
        if f.data.g < 1.4, continue; end
        r = f.data.x(2:end)-cos(f.data.b+f.data.g*f.data.x(1:end-1)); r = r(:)-coefAll(1);
        for j = 1:numel(lags)
            num(j) = num(j)+sum(r(1:end-lags(j)).*r(1+lags(j):end)); den(j) = den(j)+sum(r.^2)*(numel(r)-lags(j))/numel(r);
            count(j) = count(j)+numel(r)-lags(j);
        end
    end
end
acf = num./den; acfSe = 1./sqrt(count);
model = @(p) abs(p(1))*exp(-lags/abs(p(2)));
p = fminsearch(@(p) sum(((acf-model(p))./acfSe).^2),[0.05 30]);
slow = struct('lags',lags,'acf',acf,'se',acfSe,'fraction',abs(p(1)),'tau',abs(p(2)),'rms',sqrt(abs(p(1)))*sigmaAll);
emit(fid,'Correlation of the residual with the residual k steps later (sweep files with g >= 1.4, %d steps):\n',count(1));
emit(fid,'   k:    %s\n',sprintf('%7d',lags));
emit(fid,'   r_k:  %s\n',sprintf('%7.3f',acf));
emit(fid,'   se:   %s\n',sprintf('%7.3f',acfSe));
emit(fid,'fit r_k = f exp(-k/tau): f = %.3f, tau = %.0f steps (%.0f s): a slow part of rms %.4f under white noise of rms %.4f\n\n', ...
    slow.fraction,slow.tau,slow.tau*median([response.stepTime]),slow.rms,sqrt(1-slow.fraction)*sigmaAll);

fig = newFigure('response',[60 60 1250 760]);
tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on;
plot(qAll,xAll,'.','Color',[blue 0.25],'MarkerSize',4,'DisplayName',sprintf('measured, %d steps',numel(qAll)));
qq = linspace(min(qAll),max(qAll),400);
plot(qq,cos(qq),'k-','LineWidth',1.2,'DisplayName','cos(q)');
xlabel('Applied phase q (rad)'); ylabel('Next measured x'); grid on; legend('Location','south');
title('Every step of run 2 on one curve');
nexttile; hold on;
edges = linspace(min(qAll),max(qAll),33); mid = (edges(1:end-1)+edges(2:end))/2;
binMean = nan(size(mid)); binStd = nan(size(mid));
for j = 1:numel(mid)
    in = qAll >= edges(j) & qAll < edges(j+1);
    if nnz(in) > 20, binMean(j) = mean(xAll(in)-cos(qAll(in))); binStd(j) = std(xAll(in)-cos(qAll(in))); end
end
plot(mid,binStd,'o-','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4,'DisplayName','rms in a phase bin');
plot(mid,binMean,'s-','Color',red,'MarkerFaceColor',red,'MarkerSize',4,'DisplayName','mean in a phase bin');
yline(0,'k:','HandleVisibility','off');
xlabel('Applied phase q (rad)'); ylabel('x - cos(q)'); grid on; legend('Location','east');
title('Residual against the ideal cosine');
nexttile; hold on;
t0 = min([perGain.t]);
names = {all.name}; marks = {'o','s','^','d','v'};
for k = 1:numel(names)
    in = strcmp({perGain.run},names{k});
    plot(([perGain(in).t]-t0)/60,[perGain(in).rms],marks{min(k,end)},'MarkerSize',5,'DisplayName',names{k});
end
xlabel('Time since the first trajectory (min)'); ylabel('rms of x - cos(q)'); grid on;
legend('Location','northwest','NumColumns',numel(names)); ylim([0 0.09]);
title('Noise of one step, per gain file');
nexttile; hold on;
for k = 1:numel(all)
    s = all(k).scans;
    plot((s.t-t0)/60,s.delta,[marks{min(k,end)} '-'],'MarkerSize',5,'DisplayName',all(k).name);
end
xlabel('Time since the first trajectory (min)'); ylabel('\delta of the phase scan (rad)'); grid on;
legend('Location','northwest','NumColumns',numel(all));
title('Interferometer phase at every scan');
finishFigure(fig,outDir,'lab2_response'); close(fig);

%% 2. Replicas
emit(fid,'2. REPLICAS (%s). Spread = standard deviation over the repeats of one start; geometric mean over starts.\n',rep.name);
nSim = 2000;
replicas = struct('g',{},'spread',{},'geo',{},'simGeo',{},'simBand',{},'noiseFree',{},'sigma',{},'sigma0',{}, ...
    'stretch',{},'idealStretch',{},'lyapunov',{},'predicted1',{},'measured1',{},'x',{},'startIndex',{});
for f = rep.files
    d = f.data; nS = numel(d.starts); nR = d.repeats; nI = d.iterations;
    S = zeros(nS,nI);
    for s = 1:nS, S(s,:) = std(d.x(:,d.startIndex == s),0,2).'; end
    geo = exp(mean(log(S),1));
    res = d.x(2:end,:)-cos(d.b+d.g*d.x(1:end-1,:));
    sigma = std(res(:)); sigma0 = sqrt(mean(S(:,1).^2));
    % The same design in the noisy ideal map.
    simGeo = zeros(nSim,nI); x0 = cos(d.starts(:));
    for trial = 1:nSim
        x = repmat(x0,1,nR)+sigma*randn(nS,nR); G = zeros(1,nI); G(1) = geoSpread(x);
        for n = 2:nI
            x = cos(d.b+d.g*x)+sigma*randn(nS,nR); G(n) = geoSpread(x);
        end
        simGeo(trial,:) = G;
    end
    % The measured first values carried by the ideal map with no noise added later.
    xf = zeros(nI,size(d.x,2)); xf(1,:) = d.x(1,:);
    for n = 2:nI, xf(n,:) = cos(d.b+d.g*xf(n-1,:)); end
    Sf = zeros(nS,nI);
    for s = 1:nS, Sf(s,:) = std(xf(:,d.startIndex == s),0,2).'; end
    % Stretching per step with the noise of one step taken out: L_n^2 = (G_(n+1)^2 - sigma^2)/G_n^2.
    early = 1:3;
    stretch = sqrt(max(geo(early+1).^2-sigma^2,0))./geo(early);
    ideal = zeros(nS,nI); ideal(:,1) = x0;
    for n = 2:nI, ideal(:,n) = cos(d.b+d.g*ideal(:,n-1)); end
    idealStretch = exp(mean(log(abs(d.g*sin(d.b+d.g*ideal(:,early)))),1));
    long = orbit(0.3,d.g,d.b,20000,2000);
    lyap = estimateLyapunov(long,d.g,d.b);
    % Step 0 to step 1, start by start.
    xbar = zeros(nS,1);
    for s = 1:nS, xbar(s) = mean(d.x(1,d.startIndex == s)); end
    predicted1 = sqrt((d.g*sin(d.b+d.g*xbar)).^2.*S(:,1).^2+sigma^2);
    replicas(end+1) = struct('g',d.g,'spread',S,'geo',geo,'simGeo',mean(simGeo,1), ...
        'simBand',prctile(simGeo,[2.5 97.5],1),'noiseFree',exp(mean(log(max(Sf,1e-6)),1)),'sigma',sigma, ...
        'sigma0',sigma0,'stretch',stretch,'idealStretch',idealStretch,'lyapunov',lyap, ...
        'predicted1',predicted1,'measured1',S(:,2),'x',d.x,'startIndex',d.startIndex); %#ok<AGROW>
    emit(fid,'g = %.2f: %d starts x %d repeats x %d steps; one-step noise %.4f; spread at step 0 %.4f\n', ...
        d.g,nS,nR,nI,sigma,sigma0);
    emit(fid,'   step:        %s\n',sprintf('%6d',0:nI-1));
    emit(fid,'   measured:    %s\n',sprintf('%6.3f',geo));
    emit(fid,'   noisy map:   %s\n',sprintf('%6.3f',mean(simGeo,1)));
    emit(fid,'   2.5 %%:       %s\n',sprintf('%6.3f',prctile(simGeo,2.5,1)));
    emit(fid,'   97.5 %%:      %s\n',sprintf('%6.3f',prctile(simGeo,97.5,1)));
    inside = geo >= prctile(simGeo,2.5,1) & geo <= prctile(simGeo,97.5,1);
    emit(fid,'   %d of %d steps inside the 95 %% band of the noisy map\n',nnz(inside),nI);
    emit(fid,'   stretching per step, noise taken out, steps 0-2: %s (geometric mean %.2f)\n', ...
        sprintf('%.2f ',stretch),exp(mean(log(max(stretch,1e-3)))));
    emit(fid,'   ideal |f''| along the same starts, steps 0-2:    %s (geometric mean %.2f)\n', ...
        sprintf('%.2f ',idealStretch),exp(mean(log(idealStretch))));
    emit(fid,'   Lyapunov exponent of the ideal map: %+.3f per step (factor %.2f)\n',lyap,exp(lyap));
end
emit(fid,'\n');

fig = newFigure('replicas',[60 60 1300 780]);
tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for k = 1:numel(replicas)
    R = replicas(k); n = 0:numel(R.geo)-1;
    nexttile; hold on;
    fill([n fliplr(n)],[R.simBand(1,:) fliplr(R.simBand(2,:))],blue,'FaceAlpha',0.18,'EdgeColor','none', ...
        'DisplayName','noisy map, 95 % band');
    plot(n,R.simGeo,'-','Color',blue,'LineWidth',1.2,'DisplayName','noisy map, mean');
    plot(n,R.noiseFree,'--','Color',gray,'LineWidth',1.2,'DisplayName','first values carried without noise');
    plot(n,R.geo,'o-','Color',red,'MarkerFaceColor',red,'LineWidth',1.4,'DisplayName','measured');
    set(gca,'YScale','log','YTick',[0.01 0.03 0.1 0.3 1]); ylim([0.004 1.5]); grid on;
    xlabel('Step n'); if k == 1, ylabel('Spread between repeats'); end
    title(sprintf('g = %.1f',R.g));
    if k == 1, legend('Location','southwest'); end
end
show = [numel(replicas) numel(replicas)];
startsShown = [2 6];
for j = 1:2
    R = replicas(show(j)); n = 0:size(R.x,1)-1;
    nexttile; hold on;
    plot(n,R.x(:,R.startIndex == startsShown(j)),'-','Color',[blue 0.6],'LineWidth',1);
    plot(n,R.x(:,R.startIndex == startsShown(j)),'.','Color',blue,'MarkerSize',8);
    xlabel('Step n'); if j == 1, ylabel('x_n'); end
    ylim([-1.25 1.25]); grid on;
    title(sprintf('g = %.1f, start %d: the 10 repeats',R.g,startsShown(j)));
end
nexttile; hold on;
for k = 1:numel(replicas)
    R = replicas(k);
    plot(R.predicted1,R.measured1,marks{k},'MarkerSize',7,'LineWidth',1.2,'DisplayName',sprintf('g = %.1f',R.g));
end
plot([0.02 0.3],[0.02 0.3],'k-','HandleVisibility','off');
set(gca,'XScale','log','YScale','log'); axis([0.02 0.3 0.02 0.3]); grid on;
xlabel('Predicted: [f''(x_0)^2 s_0^2 + \sigma^2]^{1/2}'); ylabel('Measured spread at step 1');
legend('Location','northwest'); title('One step, start by start');
finishFigure(fig,outDir,'lab2_replicas'); close(fig);

%% 3. Fixed point from the seed transients
emit(fid,'3. FIXED POINT (%s). Slope of x_(n+1) against x_n near the fixed point.\n',seed.name);
gains = arrayfun(@(f) f.data.g,seed.files);
[~,pick] = min(abs(gains-1.0));
d = seed.files(pick).data;
xStar = fzero(@(z) z-cos(d.b+d.g*z),0.7); multiplier = -d.g*sin(d.b+d.g*xStar);
estimate = @(x) fixedPointSlopes(x,d.g,d.b);
measured = estimate(d.x);
nBoot = 1000; boot = zeros(nBoot,numel(measured.values));
for j = 1:nBoot
    boot(j,:) = estimate(d.x(:,randi(size(d.x,2),1,size(d.x,2)))).values;
end
res = d.x(2:end,:)-cos(d.b+d.g*d.x(1:end-1,:)); sigmaSeed = std(res(:));
nNull = 1000; null = zeros(nNull,numel(measured.values)); nullSlow = null;
tSeed = (d.timestamp-min(d.timestamp(:)))/median([response.stepTime]);   % time of every sample, in steps
for j = 1:nNull
    for kind = 1:2
        if kind == 1, noise = sigmaSeed*randn(size(d.x));
        else, noise = sqrt(1-slow.fraction)*sigmaSeed*randn(size(d.x))+slowNoise(tSeed,slow.tau,sqrt(slow.fraction)*sigmaSeed);
        end
        x = zeros(size(d.x)); x(1,:) = cos(d.starts(:)).'+noise(1,:);
        for n = 2:size(x,1), x(n,:) = cos(d.b+d.g*x(n-1,:))+noise(n,:); end
        v = estimate(x).values;
        if kind == 1, null(j,:) = v; else, nullSlow(j,:) = v; end
    end
end
emit(fid,'g = %.2f: ideal fixed point %.4f, ideal multiplier %.4f; %d trajectories x %d steps; noise %.4f\n', ...
    d.g,xStar,multiplier,size(d.x,2),size(d.x,1),sigmaSeed);
emit(fid,'measured mean of steps 10 on: %.4f (std %.4f; noise/sqrt(1-m^2) = %.4f)\n',measured.tailMean,measured.tailStd, ...
    sigmaSeed/sqrt(1-multiplier^2));
emit(fid,'%-46s %8s %8s | %8s %6s %6s | %8s %6s %6s\n','estimator','measured','boot sd','white','sd','z','w+slow','sd','z');
for j = 1:numel(measured.values)
    emit(fid,'%-46s %8.3f %8.3f | %8.3f %6.3f %6.2f | %8.3f %6.3f %6.2f\n',measured.names{j},measured.values(j),std(boot(:,j)), ...
        mean(null(:,j)),std(null(:,j)),(measured.values(j)-mean(null(:,j)))/std(null(:,j)), ...
        mean(nullSlow(:,j)),std(nullSlow(:,j)),(measured.values(j)-mean(nullSlow(:,j)))/std(nullSlow(:,j)));
end
emit(fid,'"white": the same estimator on %d simulated copies of the run, ideal map with white noise of rms %.4f.\n',nNull,sigmaSeed);
emit(fid,'"w+slow": the same total noise with the slow part of section 1 (fraction %.3f, tau %.0f steps).\n',slow.fraction,slow.tau);
emit(fid,'z = (measured - mean of the copies)/sd of the copies.\n');
fixed = struct('g',d.g,'xStar',xStar,'multiplier',multiplier,'measured',measured,'bootSd',std(boot,0,1), ...
    'nullMean',mean(null,1),'nullSd',std(null,0,1),'nullSlowMean',mean(nullSlow,1),'nullSlowSd',std(nullSlow,0,1),'sigma',sigmaSeed);
% The same two estimators on the sweep trajectories that sit on a fixed point.
emit(fid,'Sweep trajectories below g = 1.2 (steps 20 on), slope minus the ideal multiplier of that gain:\n');
emit(fid,'%5s %8s | %8s %8s | %8s %8s\n','g','ideal m','line','lags012','white','w+slow');
lowG = struct('g',{},'m',{},'line',{},'moment',{},'white',{},'slow',{},'sd',{});
for k = 1:numel(sweep)
    for f = sweep(k).files
        dd = f.data; if dd.g >= 1.2, continue; end
        xs = fzero(@(z) z-cos(dd.b+dd.g*z),[0 1]); m = -dd.g*sin(dd.b+dd.g*xs);
        [a,bm] = lagSlopes(dd.x(21:end));
        sims = zeros(300,4); tt = (0:dd.iterations-1).';
        for j = 1:300
            for kind = 1:2
                if kind == 1, noise = sigmaSeed*randn(dd.iterations,1);
                else, noise = sqrt(1-slow.fraction)*sigmaSeed*randn(dd.iterations,1)+slowNoise(tt,slow.tau,sqrt(slow.fraction)*sigmaSeed);
                end
                x = zeros(dd.iterations,1); x(1) = xs+noise(1);
                for n = 2:dd.iterations, x(n) = cos(dd.b+dd.g*x(n-1))+noise(n); end
                [sims(j,2*kind-1),sims(j,2*kind)] = lagSlopes(x(21:end));
            end
        end
        lowG(end+1) = struct('g',dd.g,'m',m,'line',a,'moment',bm,'white',mean(sims(:,1:2),1),'slow',mean(sims(:,3:4),1), ...
            'sd',std(sims,0,1)); %#ok<AGROW>
        emit(fid,'%5.2f %8.3f | %+8.3f %+8.3f | %+8.3f %+8.3f\n',dd.g,m,a-m,bm-m,mean(sims(:,1))-m,mean(sims(:,3))-m);
    end
end
if ~isempty(lowG)
    sdAll = vertcat(lowG.sd); nG = numel(lowG);
    dLine = mean([lowG.line]-[lowG.m]); dMoment = mean([lowG.moment]-[lowG.m]);
    wh = vertcat(lowG.white); sl = vertcat(lowG.slow); mm = [lowG.m].';
    emit(fid,'mean over %d gains: line %+.3f (white noise expects %+.3f, with slow part %+.3f; sd of the mean %.3f)\n', ...
        nG,dLine,mean(wh(:,1)-mm),mean(sl(:,1)-mm),sqrt(mean(sdAll(:,1).^2)/nG));
    emit(fid,'                    lags 0,1,2 %+.3f (white noise expects %+.3f, with slow part %+.3f; sd of the mean %.3f)\n', ...
        dMoment,mean(wh(:,2)-mm),mean(sl(:,2)-mm),sqrt(mean(sdAll(:,2).^2)/nG));
end
fixed.sweep = lowG;
other = seed.files(setdiff(1:numel(seed.files),pick));
for f = other
    tail = f.data.x(11:end,:);
    emit(fid,'g = %.2f seeds: steps 10 on, mean %.3f, std %.3f, range [%.3f, %.3f]\n',f.data.g,mean(tail(:)),std(tail(:)), ...
        min(tail(:)),max(tail(:)));
end
emit(fid,'\n');

fig = newFigure('fixed point',[60 60 1300 430]);
tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on;
plot(0:size(d.x,1)-1,d.x,'-','Color',[blue 0.45],'LineWidth',0.9);
yline(xStar,'k--','LineWidth',1.1);
xlabel('Step n'); ylabel('x_n'); xlim([0 20]); ylim([-1.1 1.2]); grid on;
title(sprintf('g = %.1f: %d starts fall onto the fixed point',d.g,size(d.x,2)));
nexttile; hold on;
X = d.x(3:end-1,:); Y = d.x(4:end,:);
plot(X(:),Y(:),'.','Color',[blue 0.4],'MarkerSize',6,'DisplayName','measured');
xx = linspace(min(X(:)),max(X(:)),100);
plot(xx,cos(d.b+d.g*xx),'k-','LineWidth',1.2,'DisplayName',sprintf('cos(g x), slope %.3f',multiplier));
slope = measured.values(1);
plot(xx,mean(Y(:))+slope*(xx-mean(X(:))),'-','Color',red,'LineWidth',1.4,'DisplayName',sprintf('line fit, slope %.3f',slope));
xlabel('x_n'); ylabel('x_{n+1}'); grid on; axis([0.5 0.98 0.5 0.98]); legend('Location','southwest');
title('Return map around the fixed point');
nexttile; hold on;
nE = numel(measured.values);
for j = 1:nE
    plot(mean(null(:,j))+std(null(:,j))*[-2 2],[j j]+0.05,'-','Color',blue,'LineWidth',4, ...
        'HandleVisibility',onOff(j == 1),'DisplayName','ideal map, white noise, \pm2 sd');
    plot(mean(nullSlow(:,j))+std(nullSlow(:,j))*[-2 2],[j j]+0.25,'-','Color',green,'LineWidth',4, ...
        'HandleVisibility',onOff(j == 1),'DisplayName','ideal map, white + slow noise, \pm2 sd');
    errorbar(measured.values(j),j-0.18,2*std(boot(:,j)),'horizontal','o','Color',red,'MarkerFaceColor',red, ...
        'LineWidth',1.3,'HandleVisibility',onOff(j == 1),'DisplayName','measured, \pm2 sd (bootstrap)');
end
xline(multiplier,'k--','DisplayName',sprintf('ideal multiplier %.3f',multiplier));
set(gca,'YTick',1:nE,'YTickLabel',measured.short,'YDir','reverse'); ylim([0.4 nE+0.6]); grid on;
xlabel('Slope at the fixed point'); xlim([-0.9 -0.4]); legend('Location','southoutside');
title('Five estimates of the multiplier');
finishFigure(fig,outDir,'lab2_fixed_point'); close(fig);

%% 4. Gain sweep
emit(fid,'4. GAIN SWEEP (%s). Steps 40 on of every trajectory.\n',strjoin({sweep.name},', '));
skip = 40; nSimSweep = 400;
sw = struct('g',{},'run',{},'tail',{},'std',{},'rho1',{},'sigma',{},'idealStd',{},'idealRho1',{},'idealTail',{}, ...
    'simStd',{},'simRho1',{},'simStdBand',{},'simRho1Band',{},'simTail',{},'lyapunov',{},'multiplier',{});
for k = 1:numel(sweep)
    resid = [];
    for f = sweep(k).files
        r = f.data.x(2:end)-cos(f.data.b+f.data.g*f.data.x(1:end-1)); resid = [resid; r(:)]; %#ok<AGROW>
    end
    sigmaRun = std(resid);
    for f = sweep(k).files
        dd = f.data; tail = dd.x(skip+1:end); nI = dd.iterations;
        x = cos(dd.starts(1))*ones(1,nSimSweep); sim = zeros(nI,nSimSweep);
        x = x+sigmaRun*randn(1,nSimSweep); sim(1,:) = x;
        for n = 2:nI, x = cos(dd.b+dd.g*x)+sigmaRun*randn(1,nSimSweep); sim(n,:) = x; end
        simTail = sim(skip+1:end,:);
        ideal = orbit(cos(dd.starts(1)),dd.g,dd.b,numel(tail),2000);
        long = orbit(0.3,dd.g,dd.b,5000,2000);
        xs = fzero(@(z) z-cos(dd.b+dd.g*z),[0 1]);
        simStd = std(simTail,0,1); simRho = autoCorrColumns(simTail,1);
        sw(end+1) = struct('g',dd.g,'run',sweep(k).name,'tail',tail(:),'std',std(tail),'rho1',autoCorrColumns(tail(:),1), ...
            'sigma',sigmaRun,'idealStd',std(long),'idealRho1',autoCorrColumns(long(:),1),'idealTail',ideal(:), ...
            'simStd',mean(simStd),'simRho1',mean(simRho),'simStdBand',prctile(simStd,[2.5 97.5]), ...
            'simRho1Band',prctile(simRho,[2.5 97.5]),'simTail',simTail(:,1),'lyapunov',estimateLyapunov(long,dd.g,dd.b), ...
            'multiplier',-dd.g*sin(dd.b+dd.g*xs)); %#ok<AGROW>
    end
    emit(fid,'%s: %d gains from %.2f to %.2f, noise of one step %.4f\n',sweep(k).name,numel(sweep(k).files), ...
        sweep(k).files(1).data.g,sweep(k).files(end).data.g,sigmaRun);
end
[~,order] = sort([sw.g]); sw = sw(order); g = [sw.g];
stdBand = vertcat(sw.simStdBand); rhoBand = vertcat(sw.simRho1Band);
inStd = [sw.std] >= stdBand(:,1).' & [sw.std] <= stdBand(:,2).';
inRho = [sw.rho1] >= rhoBand(:,1).' & [sw.rho1] <= rhoBand(:,2).';
gDouble = fzero(@(gg) gg*sin(gg*fzero(@(z) z-cos(gg*z),[0 1]))-1,[1 1.6]);
firstChaos = g(find([sw.lyapunov] > 0,1));
emit(fid,'ideal map: fixed point loses stability at g = %.4f; first gain of the grid with a positive Lyapunov exponent: %.2f\n', ...
    gDouble,firstChaos);
emit(fid,'std of the tail inside the 95 %% band of the noisy map at %d of %d gains; lag-1 correlation at %d of %d\n', ...
    nnz(inStd),numel(g),nnz(inRho),numel(g));
emit(fid,'%5s %4s | %7s %7s %15s | %7s %7s %15s | %7s %7s\n','g','run','std','noisy','95 % band','rho1','noisy','95 % band','ideal m','lyap');
for k = 1:numel(sw)
    emit(fid,'%5.2f %4s | %7.3f %7.3f [%6.3f,%6.3f] | %7.3f %7.3f [%6.3f,%6.3f] | %7.3f %7.3f\n',sw(k).g,sw(k).run,sw(k).std, ...
        sw(k).simStd,stdBand(k,1),stdBand(k,2),sw(k).rho1,sw(k).simRho1,rhoBand(k,1),rhoBand(k,2),sw(k).multiplier,sw(k).lyapunov);
end
emit(fid,'\n');

fig = newFigure('bifurcation',[60 60 1350 820]);
tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
panels = {'tail','simTail','idealTail'};
titles = {sprintf('Measured: %d gains, steps %d to %d',numel(g),skip,numel(sw(1).tail)+skip-1), ...
    'Ideal map with the measured noise','Ideal map, no noise'};
for p = 1:3
    nexttile; hold on;
    for k = 1:numel(sw)
        v = sw(k).(panels{p});
        plot(sw(k).g*ones(size(v)),v,'.','Color',[0.1 0.1 0.1],'MarkerSize',3);
    end
    xline(gDouble,':','Color',red,'LineWidth',1.1);
    xlabel('Gain g'); if p == 1, ylabel('x_n'); end
    xlim([g(1)-0.03 g(end)+0.03]); ylim([-1.25 1.25]); grid on; title(titles{p});
end
nexttile; hold on;
fill([g fliplr(g)],[stdBand(:,1).' fliplr(stdBand(:,2).')],blue,'FaceAlpha',0.18,'EdgeColor','none','DisplayName','noisy map, 95 % band');
plot(g,[sw.simStd],'-','Color',blue,'LineWidth',1.2,'DisplayName','noisy map, mean');
plot(g,[sw.idealStd],'--','Color',gray,'LineWidth',1.2,'DisplayName','ideal map');
plot(g,[sw.std],'o','Color',red,'MarkerFaceColor',red,'MarkerSize',4,'DisplayName','measured');
xlabel('Gain g'); ylabel('Standard deviation of x_n'); grid on; xlim([g(1) g(end)]);
legend('Location','northwest'); title('Size of the attractor');
nexttile; hold on;
fill([g fliplr(g)],[rhoBand(:,1).' fliplr(rhoBand(:,2).')],blue,'FaceAlpha',0.18,'EdgeColor','none','DisplayName','noisy map, 95 % band');
plot(g,[sw.simRho1],'-','Color',blue,'LineWidth',1.2,'DisplayName','noisy map, mean');
stable = g < gDouble;
plot(g(stable),[sw(stable).multiplier],'k--','LineWidth',1.2,'DisplayName','ideal multiplier f''(x*)');
plot(g,[sw.rho1],'o','Color',red,'MarkerFaceColor',red,'MarkerSize',4,'DisplayName','measured');
xlabel('Gain g'); ylabel('Correlation of x_n with x_{n+1}'); grid on; xlim([g(1) g(end)]); ylim([-1.05 0.3]);
legend('Location','north'); title('Step-to-step correlation');
nexttile; hold on;
plot(g,[sw.lyapunov],'-','Color',green,'LineWidth',1.4);
yline(0,'k:'); xlabel('Gain g'); ylabel('Lyapunov exponent (per step)'); grid on; xlim([g(1) g(end)]);
title('Where the ideal map is chaotic');
finishFigure(fig,outDir,'lab2_bifurcation'); close(fig);

%% 5. EDMD across trajectories
emit(fid,'5. EDMD. Train on two trajectories in three, test on the third; x is divided by %.1f for the dictionary.\n',1.2);
scale = 1.2; horizon = 8;
sets = struct('label',{},'d',{});
for f = seed.files, sets(end+1) = struct('label',sprintf('%s g=%.1f',seed.name,f.data.g),'d',f.data); end %#ok<AGROW>
sets(end+1) = struct('label',sprintf('%s g=%.1f',rep.name,rep.files(end).data.g),'d',rep.files(end).data);
edmd = struct('label',{},'g',{},'rmse',{},'names',{},'eigenvalues',{},'lowEigenvalues',{},'nTrain',{},'nTest',{},'sigma',{},'climate',{});
emit(fid,'RMSE against the measured x_(n+h), h = 1..%d\n',horizon);
for k = 1:numel(sets)
    dd = sets(k).d; nT = size(dd.x,2); test = 3:3:nT; train = setdiff(1:nT,test);
    X = dd.x(1:end-1,train); Y = dd.x(2:end,train);
    opts = struct('dictionary','chebyshev','degree',12,'ridge',1e-10);
    low = opts; low.degree = 4;
    m12 = fitEDMD(X(:)/scale,Y(:)/scale,opts); m4 = fitEDMD(X(:)/scale,Y(:)/scale,low);
    mu = mean(X(:));
    lin = fitEDMD(X(:)-mu,Y(:)-mu,struct('dictionary','linear','degree',1,'ridge',0));
    h = min(horizon,size(dd.x,1)-1);
    nStart = size(dd.x,1)-h;
    x0 = dd.x(1:nStart,test); truth = zeros(h+1,numel(x0));
    for j = 0:h, v = dd.x(1+j:nStart+j,test); truth(j+1,:) = v(:).'; end
    rmse = @(p) sqrt(mean((p-truth).^2,2)).';
    idealPath = zeros(h+1,numel(x0)); idealPath(1,:) = x0(:).';
    for j = 1:h, idealPath(j+1,:) = cos(dd.b+dd.g*idealPath(j,:)); end
    r = [rmse(scale*predictEDMD(m12,x0(:)/scale,h)); rmse(scale*predictEDMD(m4,x0(:)/scale,h)); ...
        rmse(predictEDMD(lin,x0(:)-mu,h)+mu); rmse(idealPath)];
    res = Y(:)-cos(dd.b+dd.g*X(:));
    edmd(k) = struct('label',sets(k).label,'g',dd.g,'rmse',r(:,2:end),'names',{{'EDMD degree 12','EDMD degree 4','linear DMD','ideal map'}}, ...
        'eigenvalues',m12.eigenvalues,'lowEigenvalues',m4.eigenvalues,'nTrain',numel(X),'nTest',numel(x0), ...
        'sigma',std(res),'climate',std(dd.x(:,test),0,'all'));
    emit(fid,'%s: %d training pairs, %d test starts; noise of one step %.4f; std of the test data %.3f\n', ...
        sets(k).label,numel(X),numel(x0),std(res),edmd(k).climate);
    for j = 1:4, emit(fid,'   %-15s %s\n',edmd(k).names{j},sprintf('%7.3f',r(j,2:end))); end
    emit(fid,'   leading eigenvalues, degree 4:  %s\n',leading(m4.eigenvalues,5));
    emit(fid,'   leading eigenvalues, degree 12: %s\n',leading(m12.eigenvalues,5));
end
emit(fid,'ideal multiplier at g = %.1f: %.4f, squared %.4f\n\n',fixed.g,fixed.multiplier,fixed.multiplier^2);

fig = newFigure('edmd',[60 60 1300 760]);
tiledlayout(fig,2,numel(edmd),'TileSpacing','compact','Padding','compact');
styles = {'o-','s-','^-','k--'}; colors = {red,blue,green,[0 0 0]};
for k = 1:numel(edmd)
    nexttile; hold on;
    hh = 1:size(edmd(k).rmse,2);
    for j = 1:4
        plot(hh,edmd(k).rmse(j,:),styles{j},'Color',colors{j},'LineWidth',1.3,'MarkerSize',5,'DisplayName',edmd(k).names{j});
    end
    yline(edmd(k).sigma,':','Color',gray,'LineWidth',1.3,'DisplayName','noise of one step');
    yline(edmd(k).climate,'-.','Color',gray,'LineWidth',1.3,'DisplayName','std of the data');
    xlabel('Steps ahead'); if k == 1, ylabel('RMSE on held-out trajectories'); end
    grid on; ylim([0 max(0.2,1.25*edmd(k).climate)]); title(edmd(k).label);
    if k == 1, legend('Location','northeast'); end
end
for k = 1:numel(edmd)
    nexttile; hold on;
    th = linspace(0,2*pi,200); plot(cos(th),sin(th),'-','Color',gray,'HandleVisibility','off');
    plot(real(edmd(k).eigenvalues),imag(edmd(k).eigenvalues),'o','Color',red,'MarkerSize',6,'LineWidth',1.2,'DisplayName','degree 12');
    plot(real(edmd(k).lowEigenvalues),imag(edmd(k).lowEigenvalues),'x','Color',blue,'MarkerSize',9,'LineWidth',1.6,'DisplayName','degree 4');
    if abs(edmd(k).g-fixed.g) < 1e-9
        plot(fixed.multiplier.^(0:3),zeros(1,4),'k+','MarkerSize',11,'LineWidth',1.4,'DisplayName','powers of the ideal multiplier');
    end
    axis equal; axis([-1.2 1.2 -1.2 1.2]); grid on; xlabel('Re'); if k == 1, ylabel('Im'); end
    title('Eigenvalues of K'); legend('Location','southoutside','NumColumns',3);
end
finishFigure(fig,outDir,'lab2_edmd'); close(fig);

result = struct('response',rmfield(response,{'q','x'}),'pooled',struct('coef',coefAll,'se',seAll,'sigma',sigmaAll), ...
    'perGain',perGain,'scans',{{all.scans}},'replicas',replicas,'fixed',fixed,'slow',slow,'sweep',sw,'edmd',edmd, ...
    'gDouble',gDouble,'outDir',outDir);
save(fullfile(outDir,'lab2_analysis.mat'),'result','-v7');
fprintf('Wrote %s\n',outDir);
end

function run = loadRun(labDir,name)
listing = dir(fullfile(labDir,name,'trajectories_g*.mat'));
if isempty(listing), error('OpticalChaos:LabAnalysis','No trajectory files in %s.',fullfile(labDir,name)); end
files = struct('data',cell(1,numel(listing)));
for k = 1:numel(listing)
    loaded = load(fullfile(labDir,name,listing(k).name),'data'); files(k).data = loaded.data;
end
[~,order] = sort(arrayfun(@(f) min(f.data.timestamp(:)),files)); files = files(order);
scans = struct('t',[],'A',[],'B',[],'delta',[],'visibility',[],'residual',[],'label',{{}});
seen = [];
for k = 1:numel(files)
    d = files(k).data;
    for j = 1:numel(d.calibrations)
        if any(seen == d.scanNumbers(j)), continue; end
        seen(end+1) = d.scanNumbers(j); %#ok<AGROW>
        first = find(d.calibrationIndex == j,1);
        scans = addScan(scans,d.calibrations{j},d.timestamp(1,first),sprintf('%d',d.scanNumbers(j)));
    end
end
afterFile = fullfile(labDir,name,'measured_calibration_after.mat');
if isfile(afterFile)
    loaded = load(afterFile,'after');
    scans = addScan(scans,loaded.after,max(files(end).data.timestamp(:)),'last');
end
run = struct('name',name,'files',files,'scans',scans);
end

function scans = addScan(scans,c,t,label)
scans.t(end+1) = t; scans.A(end+1) = c.A; scans.B(end+1) = c.B; scans.delta(end+1) = c.delta;
scans.visibility(end+1) = c.visibility; scans.residual(end+1) = c.relativeResidual; scans.label{end+1} = label;
end

function [q,x] = appliedPairs(d)
% Phase put on the SLM before each frame: the start phase, then g*x of the frame before.
q = [reshape(d.starts(d.startIndex),1,[]); d.b+d.g*d.x(1:end-1,:)];
x = d.x;
keep = ~isnan(x); q = q(keep); x = x(keep);
end

function x = orbit(x0,g,b,nKeep,nSkip)
for n = 1:nSkip, x0 = cos(b+g*x0); end
x = zeros(nKeep,1);
for n = 1:nKeep, x0 = cos(b+g*x0); x(n) = x0; end
end

function g = geoSpread(x)
g = exp(mean(log(std(x,0,2))));
end

function out = fixedPointSlopes(x,g,b)
% x: steps by trajectories. Four estimates of the slope of the map at its fixed point.
tail = x(11:end,:); center = mean(tail(:));
X = x(3:end-1,:); Y = x(4:end,:);
near = abs(X-center) < 0.3;
c1 = [ones(nnz(near),1) X(near)-center]\Y(near);
c2 = [ones(nnz(near),1) X(near)-center (X(near)-center).^2]\Y(near);
Xw = X-mean(X,1); Yw = Y-mean(Y,1);
within = (Xw(:)'*Yw(:))/(Xw(:)'*Xw(:));
Xa = x(1:end-1,:); Ya = x(2:end,:);
coef = [ones(numel(Xa),1) cos(b+g*Xa(:)) -sin(b+g*Xa(:))]\Ya(:);
F = @(z) coef(1)+coef(2)*cos(b+g*z)-coef(3)*sin(b+g*z);
zs = fzero(@(z) z-F(z),center);
cosine = -g*coef(2)*sin(b+g*zs)-g*coef(3)*cos(b+g*zs);
[~,moment] = lagSlopes(x(6:end,:));
out.values = [c1(2) c2(2) within cosine moment];
out.names = {'straight line, steps 2 on, |x-x*|<0.3','quadratic, same points, slope at x*', ...
    'straight line, each trajectory about its mean','fitted a+c cos(gx)-s sin(gx), slope at x*', ...
    'lags 0,1,2: (c2-c1)/(c1-c0), slow baseline allowed'};
out.short = {'line','quadratic','line, own mean','fitted cosine','lags 0,1,2'};
out.tailMean = center; out.tailStd = std(tail(:));
end

function [line,moment] = lagSlopes(x)
% x: steps by trajectories, each column taken about its own mean. With covariances
% c_k = <x_n x_(n+k)>: an AR(1) fluctuation of multiplier m has c_k = m^k V, and a baseline
% that moves slowly adds the same V_s to every c_k. Then c1/c0 is pulled towards +1 and
% (c2-c1)/(c1-c0) = m exactly.
x = x-mean(x,1);
c0 = mean(x(1:end-2,:).*x(1:end-2,:),'all'); c1 = mean(x(1:end-2,:).*x(2:end-1,:),'all');
c2 = mean(x(1:end-2,:).*x(3:end,:),'all');
line = c1/c0; moment = (c2-c1)/(c1-c0);
end

function s = slowNoise(t,tau,rms)
% Stationary Gaussian noise with correlation exp(-|dt|/tau), sampled at the times t
% (in steps, any shape; one continuous record in time order).
[ts,order] = sort(t(:)); v = zeros(size(ts)); v(1) = randn;
for k = 2:numel(ts)
    a = exp(-(ts(k)-ts(k-1))/tau); v(k) = a*v(k-1)+sqrt(1-a^2)*randn;
end
s = zeros(size(t)); s(order) = rms*v;
end

function [coef,se,residual] = leastSquares(design,y)
coef = design\y; residual = y-design*coef;
dof = max(numel(y)-size(design,2),1);
se = sqrt(diag(inv(design.'*design))*(residual.'*residual)/dof);
end

function c = autoCorrColumns(x,lag)
a = x(1:end-lag,:)-mean(x(1:end-lag,:),1); b = x(1+lag:end,:)-mean(x(1+lag:end,:),1);
c = sum(a.*b,1)./sqrt(sum(a.^2,1).*sum(b.^2,1));
end

function text = leading(values,count)
values = values(abs(values) < 1.5);
[~,order] = sort(abs(values),'descend'); values = values(order(1:min(count,numel(order))));
parts = cell(1,numel(values));
for k = 1:numel(values)
    if abs(imag(values(k))) < 1e-9, parts{k} = sprintf('%.3f',real(values(k)));
    else, parts{k} = sprintf('%.3f%+.3fi',real(values(k)),imag(values(k))); end
end
text = strjoin(parts,', ');
end

function s = onOff(flag)
if flag, s = 'on'; else, s = 'off'; end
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
