function result = run_virtual_experiment(cfg)
%RUN_VIRTUAL_EXPERIMENT Full FFT feedback and independent EDMD validation.
% Noisy comparison isolates additive read noise using the ideal calibration.
% The accompanying gain sweep is the calibrated reduced stochastic map,
% not thousands of full-camera runs. Its LE is conditional on common noise.
if nargin < 1, cfg = setupProject(); end
calibration = run_calibration(cfg);
options = cfg.virtual;
io = makeVirtualExperiment(cfg.optics,options);
ideal = runFeedbackLoop(io,cfg.optics,calibration,options);
noisyOptions = options;
noisyOptions.readNoiseStd = .01*calibration.B/sqrt(nnz(calibration.roiMask));
io = makeVirtualExperiment(cfg.optics,noisyOptions);
noisy = runFeedbackLoop(io,cfg.optics,calibration,noisyOptions);
validationOptions = options; validationOptions.q0 = acos(-.613);
validationOptions.seed = options.seed+101;
io = makeVirtualExperiment(cfg.optics,validationOptions);
idealValidation = runFeedbackLoop(io,cfg.optics,calibration,validationOptions);
validationOptions.readNoiseStd = noisyOptions.readNoiseStd;
io = makeVirtualExperiment(cfg.optics,validationOptions);
noisyValidation = runFeedbackLoop(io,cfg.optics,calibration,validationOptions);

burn = min(200,floor(options.iterations/4));
idealLE = estimateLyapunov(ideal.x(burn+1:end),options.g,options.b);
noisyConditionalLE = estimateLyapunov(noisy.x(burn+1:end),options.g,options.b);
idealResidual = ideal.x(2:end)-cos(options.b+options.g*ideal.x(1:end-1));
observedNoiseStd = std(noisy.x-noisy.latentX);
fitOptions = struct('dictionary','chebyshev','degree',12,'ridge',1e-8);
idealModel = fitEDMD(ideal.x(1:end-1),ideal.x(2:end),fitOptions);
noisyModel = fitEDMD(noisy.x(1:end-1),noisy.x(2:end),fitOptions);
horizon = min(30,floor(options.iterations/5));
starts = (burn+1):10:(options.iterations-horizon);
idealPred = predictEDMD(idealModel,idealValidation.x(starts),horizon);
noisyPred = predictEDMD(noisyModel,noisyValidation.x(starts),horizon);
idealTruth = zeros(horizon+1,numel(starts)); noisyTruth = idealTruth;
for h = 0:horizon
    idealTruth(h+1,:) = idealValidation.x(starts+h).';
    noisyTruth(h+1,:) = noisyValidation.x(starts+h).';
end
idealRMSE = sqrt(mean((idealPred-idealTruth).^2,2));
noisyRMSE = sqrt(mean((noisyPred-noisyTruth).^2,2));

fig = figure('Name','Virtual optical feedback','Position',[80 80 1150 760]);
tiledlayout(2,2); shown = 1:min(100,options.iterations);
nexttile; plot(shown-1,ideal.x(shown),'-o','MarkerSize',3); hold on
plot(shown-1,noisy.x(shown),'-','LineWidth',1); grid on
xlabel('Feedback iteration n'); ylabel('Normalized signal x_n');
legend('Ideal full FFT','Read noise, \sigma_x=0.01','Location','best');
title(sprintf('Full-camera feedback at gain %.2f',options.g));
nexttile; plot(ideal.x(burn+1:end-1),ideal.x(burn+2:end),'.'); hold on
plot(noisy.x(burn+1:end-1),noisy.x(burn+2:end),'.');
xlabel('x_n'); ylabel('x_{n+1}'); title('Measured return maps'); grid on
nexttile; plot(noisy.x-noisy.latentX); grid on
xlabel('Iteration'); ylabel('Measured x - noise-free optical x');
title(sprintf('Observed noise standard deviation %.4f',observedNoiseStd));
nexttile; plot(0:horizon,idealRMSE,'-o',0:horizon,noisyRMSE,'-s'); grid on
xlabel('Prediction horizon'); ylabel('Held-out RMSE');
legend('Ideal EDMD','Noisy EDMD','Location','best'); title('Independent validation runs');
saveProjectFigure(fig,cfg.resultsDir,'virtual_feedback_comparison');

% Vectorized reduced camera model: independent noise for each parameter.
gains = linspace(0,4,801); xIdeal = .123*ones(size(gains)); xNoisy = xIdeal;
stream = RandStream('mt19937ar','Seed',cfg.seed+900);
saved = 150; transient = 2000; samples = 2000;
gainIdeal = zeros(saved,numel(gains)); gainNoisy = gainIdeal;
sumIdeal = zeros(size(gains)); sumNoisy = sumIdeal;
for k = 1:transient+samples
    if k > transient
        sumIdeal = sumIdeal+log(max(abs(-gains.*sin(options.b+gains.*xIdeal)),realmin));
        sumNoisy = sumNoisy+log(max(abs(-gains.*sin(options.b+gains.*xNoisy)),realmin));
    end
    xIdeal = cos(options.b+gains.*xIdeal);
    xNoisy = cos(options.b+gains.*xNoisy)+.01*randn(stream,size(gains));
    if k > transient+samples-saved
        row = k-(transient+samples-saved);
        gainIdeal(row,:) = xIdeal; gainNoisy(row,:) = xNoisy;
    end
end
gainIdealLE = sumIdeal/samples; gainNoisyConditionalLE = sumNoisy/samples;
gainIdealLE(1) = -Inf; gainNoisyConditionalLE(1) = -Inf;
fig = figure('Name','Noise and bifurcations','Position',[80 80 1150 750]);
tiledlayout(2,2);
nexttile; plot(gains,gainIdeal,'.','MarkerSize',1,'Color',[.15 .25 .5]);
xlabel('Gain g (rad)'); ylabel('x'); title('Ideal reduced map');
nexttile; plot(gains,gainNoisy,'.','MarkerSize',1,'Color',[.65 .25 .15]);
xlabel('Gain g (rad)'); ylabel('Measured x'); title('Additive read noise: \sigma_x=0.01');
nexttile([1 2]); plot(gains,gainIdealLE,gains,gainNoisyConditionalLE); yline(0,'k:');
ylim([-3 1.5]); grid on; xlabel('Gain g (rad)'); ylabel('Exponent per iteration');
legend('Deterministic LE','Common-noise conditional LE','Location','best');
title('Reduced calibrated model; noisy exponent does not establish deterministic chaos');
saveProjectFigure(fig,cfg.resultsDir,'virtual_noise_bifurcation');
result = struct('ideal',ideal,'noisy',noisy,'idealValidation',idealValidation, ...
    'noisyValidation',noisyValidation,'idealLE',idealLE, ...
    'noisyConditionalLE',noisyConditionalLE,'idealMapMaxResidual',max(abs(idealResidual)), ...
    'observedNoiseStd',observedNoiseStd,'idealModel',idealModel,'noisyModel',noisyModel, ...
    'idealRMSE',idealRMSE,'noisyRMSE',noisyRMSE,'gains',gains, ...
    'gainIdeal',gainIdeal,'gainNoisy',gainNoisy, ...
    'gainIdealLE',gainIdealLE,'gainNoisyConditionalLE',gainNoisyConditionalLE);
save(fullfile(cfg.resultsDir,'virtual_experiment.mat'),'result','cfg','-v7');
fprintf('Full FFT map residual %.3g; ideal LE %.5f; noise std %.5f\n', ...
    result.idealMapMaxResidual,idealLE,observedNoiseStd);
end
