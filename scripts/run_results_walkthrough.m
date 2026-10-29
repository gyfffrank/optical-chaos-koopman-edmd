function result = run_results_walkthrough(cfg)
%RUN_RESULTS_WALKTHROUGH Explain saved bifurcations and held-out EDMD results.
% Uses the original fitted models without tuning or changing training data.
% Adds a constant predictor based solely on training outputs as a baseline.
if nargin < 1, cfg=setupProject(); end
bif=load(fullfile(cfg.resultsDir,'bifurcation_study.mat'),'result');
study=load(fullfile(cfg.resultsDir,'edmd_study.mat'),'result');
bif=bif.result; study=study.result;
blue=[0.08 0.35 0.65]; orange=[0.83 0.30 0.08]; grey=[0.45 0.45 0.45];

fig=figure('Visible','off','Color','w','Position',[80 80 1100 800]);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
nexttile([2 1]); hold on;
for j=1:size(bif.gain.states,3)
    plot(bif.gain.parameter,bif.gain.states(:,:,j),'.','Color',blue, ...
        'MarkerSize',1,'HandleVisibility','off');
end
xline(bif.threshold.g,'--', ...
    'Color',orange,'LineWidth',1.3,'HandleVisibility','off');
xline(2.6,':','Color',grey,'LineWidth',1.2,'HandleVisibility','off');
text(bif.threshold.g,1.09,'First split: g=1.31916','Color',orange,'HorizontalAlignment','center');
text(2.6,1.09,'Period-four window: g=2.6','Color',grey,'HorizontalAlignment','center');
xlim([0 4]); ylim([-1.05 1.16]); grid on
xlabel('Feedback gain g (radians)'); ylabel('Long-run state x');
title('Period doubling, chaos and periodic windows (b=0)');
nexttile; hold on;
for j=1:size(bif.gain.lyapunov,2)
    plot(bif.gain.parameter,bif.gain.lyapunov(:,j),'Color',blue,'LineWidth',.8);
end
yline(0,'k--'); xline(bif.threshold.g,'--','Color',orange); xline(2.6,':','Color',grey);
xlim([0 4]); ylim([-2 0.8]); grid on
xlabel('Feedback gain g (radians)'); ylabel('Lyapunov exponent');
title('Positive: nearby states separate on average; negative: perturbations decay');
saveProjectFigure(fig,cfg.resultsDir,'walkthrough_bifurcation'); close(fig);

g=2; x0=.123; perturbation=1e-8; n=(0:180).';
original=simulateCosineMap(x0,g,0,0,numel(n));
nearby=simulateCosineMap(x0+perturbation,g,0,0,numel(n));
stable=simulateCosineMap(x0,.5,0,0,numel(n));
stableNearby=simulateCosineMap(x0+perturbation,.5,0,0,numel(n));
orbit=simulateCosineMap(x0,g,0,3000,4096);
lambda=estimateLyapunov(orbit,g,0);
fig=figure('Visible','off','Color','w','Position',[80 80 1100 690]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(n,original,'-','Color',blue,'LineWidth',1); hold on;
plot(n,nearby,'--','Color',orange,'LineWidth',1);
xlabel('Feedback iteration n'); ylabel('State x_n'); grid on
title('Deterministic chaos, g=2: initial states differ by only 10^{-8}');
legend('x_0 = 0.123','x_0 = 0.123 + 10^{-8}','Location','southoutside','Orientation','horizontal');
nexttile;
semilogy(n,max(abs(original-nearby),eps),'Color',orange,'LineWidth',1.3); hold on;
semilogy(n,max(abs(stable-stableNearby),eps),'Color',blue,'LineWidth',1.3);
ref=perturbation*exp(lambda*n); use=ref<.2;
semilogy(n(use),ref(use),'--','Color',grey,'LineWidth',1);
xlabel('Feedback iteration n'); ylabel('Absolute separation (log scale)');
ylim([1e-16 2]); grid on; set(gca,'YMinorGrid','off','XMinorGrid','off');
legend('Chaotic map, g=2','Stable map, g=0.5','10^{-8} exp(0.156 n), reference slope', ...
    'Location','southoutside','Orientation','horizontal');
title('Chaotic separation grows and saturates; stable separation reaches roundoff');
saveProjectFigure(fig,cfg.resultsDir,'walkthrough_chaos'); close(fig);

r=study.regimes(find(study.gains==2,1)); h=(0:study.settings.horizon).';
trainingY=[];
for k=1:numel(study.trainSeeds)
    x=simulateCosineMap(study.trainSeeds(k),2,0,0,study.settings.trainLength+1);
    trainingY=[trainingY;x(2:end)]; %#ok<AGROW>
end
trainingMean=mean(trainingY);
meanRMSE=sqrt(mean((trainingMean-r.truth).^2,2));
meanRMSE(1)=0; % All predictors are initialized from the known state.
exampleIndex=10; % Same example as the original four-regime prediction figure.
fig=figure('Visible','off','Color','w','Position',[80 80 1100 920]);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(h,r.truth(:,exampleIndex),'k.-','LineWidth',1.1,'MarkerSize',9); hold on;
plot(h,r.prediction(:,exampleIndex),'o--','Color',orange,'MarkerSize',3,'LineWidth',1.2);
xlabel('Forecast horizon h (iterations)'); ylabel('State x'); grid on
legend('Exact cosine map','Degree-12 Chebyshev EDMD','Location','southoutside','Orientation','horizontal');
title(sprintf('One held-out initial state, x_0=%.3f: an illustrative trajectory',study.validationSeeds(exampleIndex)));
nexttile;
semilogy(h(2:end),r.rmse(2:end),'-','Color',orange,'LineWidth',1.5); hold on;
semilogy(h(2:end),r.polynomialRMSE(2:end),'--','Color',blue,'LineWidth',1.2);
semilogy(h(2:end),r.linearRMSE(2:end),':','Color',grey,'LineWidth',1.3);
semilogy(h(2:end),meanRMSE(2:end),'k-.','LineWidth',1);
xlim([1 h(end)]); ylim([1e-10 1.2]); yticks(10.^(-10:2:0)); grid on;
set(gca,'YMinorGrid','off','XMinorGrid','off');
xlabel('Forecast horizon h (iterations)'); ylabel('RMSE across 19 initial states');
legend('Chebyshev EDMD','Polynomial EDMD','Linear DMD (x only)','Training-mean baseline', ...
    'Location','southoutside','Orientation','horizontal');
title('Aggregate errors: one accurate first step does not guarantee a long forecast');
nexttile;
plot(h(2:11),r.rmse(2:11),'o-','Color',orange,'LineWidth',1.5,'MarkerSize',5); hold on;
plot(h(2:11),meanRMSE(2:11),'k-.','LineWidth',1.1);
xlim([1 10]); ylim([0 .65]); xticks(1:10); grid on;
xlabel('Forecast horizon h (iterations)'); ylabel('RMSE (linear scale)');
title('First 10 steps: EDMD error is 0.035 at step 3, 0.152 at step 4, 0.471 at step 5');
legend('Chebyshev EDMD','Training-mean baseline','Location','southoutside','Orientation','horizontal');
saveProjectFigure(fig,cfg.resultsDir,'walkthrough_edmd_chaos'); close(fig);

selectedH=[1 2 3 4 5 10 30 60];
selectedH=selectedH(selectedH<=h(end));
scores=table(selectedH.',r.rmse(selectedH+1),r.polynomialRMSE(selectedH+1), ...
    r.linearRMSE(selectedH+1),meanRMSE(selectedH+1), ...
    'VariableNames',{'Horizon','ChebyshevRMSE','PolynomialRMSE','LinearDMDRMSE','TrainingMeanRMSE'});
result=struct('scores',scores,'trainingMean',trainingMean, ...
    'lambda',lambda,'doublingTime',log(2)/lambda,'exampleIndex',exampleIndex, ...
    'prediction',r.prediction,'truth',r.truth,'meanRMSE',meanRMSE, ...
    'initialPerturbation',perturbation,'n',n,'original',original,'nearby',nearby);
save(fullfile(cfg.resultsDir,'results_walkthrough.mat'),'result');
writetable(scores,fullfile(cfg.resultsDir,'edmd_chaos_scores.csv'));
disp(scores);
fprintf('Chaotic perturbation average doubling time %.4f iterations.\n',result.doublingTime);
end
