function result = run_fourier_simulation(cfg)
%RUN_FOURIER_SIMULATION Phase scan, physical FFT coordinates, and finite ROI.
% Run from CourseProject after cfg=setupProject(). No hardware is used.
if nargin<1, cfg=setupProject(); end
if ~isfield(cfg,'optics'), cfg.optics=defaultOpticsConfig(); end
optics=cfg.optics;
model=prepareFourierModel(optics);
theta=linspace(0,2*pi,65).';
signal=scanResponse(theta,optics,model);
calibration=calibrateInterference(theta,signal);
if ~calibration.passed
    error('opticalChaos:CalibrationFailed','Baseline optical calibration failed: %s', ...
        strjoin(calibration.failureReasons,' '));
end

fig=figure('Name','Two-region SLM model','Position',[100 100 1100 420]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile;
imagesc(model.geometry.xSLM*1e3,model.geometry.ySLM*1e3,model.amplitude);
axis image xy; colorbar; xlabel('SLM x (mm)'); ylabel('SLM y (mm)');
title('Gaussian field amplitude');
nexttile;
phase=mod(model.commonPhase+(pi/2)*model.mask2,2*pi);
imagesc(model.geometry.xSLM*1e3,model.geometry.ySLM*1e3,phase);
axis image xy; colorbar; clim([0 2*pi]);
xlabel('SLM x (mm)'); ylabel('SLM y (mm)'); title('Phase mask: relative phase \pi/2');
saveProjectFigure(fig,cfg.resultsDir,'05_slm_phase_mask');

phases=[0 pi/2 pi]; frames=zeros([optics.gridSize numel(phases)]);
powerErrors=zeros(size(phases));
for k=1:numel(phases)
    [frames(:,:,k),info]=simulateFourierCamera(model.commonPhase+phases(k)*model.mask2,optics,model);
    powerErrors(k)=info.powerRelativeError;
end
fig=figure('Name','Fourier-plane optical intensity','Position',[80 100 1400 430]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
maxIntensity=max(frames(:));
for k=1:numel(phases)
    nexttile;
    imagesc(model.xFocal*1e3,model.yFocal*1e3,frames(:,:,k));
    axis image xy; clim([0 maxIntensity]); colorbar;
    xlabel('Fourier x (mm)'); ylabel('Fourier y (mm)');
    title(sprintf('Relative phase = %.2f rad',phases(k)));
    hold on; outlineROI(model);
    % Zoom to the controlled feature while retaining physical coordinates.
    [rr,cc]=find(model.roiMask);
    centerX=mean(model.xFocal(unique(cc))); centerY=mean(model.yFocal(unique(rr)));
    halfRange=8*max(abs(diff(model.xFocal(1:2))),abs(diff(model.yFocal(1:2))));
    xlim(1e3*(centerX+[-halfRange halfRange]));
    ylim(1e3*(centerY+[-halfRange halfRange]));
end
saveProjectFigure(fig,cfg.resultsDir,'06_fourier_intensities');

fig=figure('Name','Interference calibration','Position',[100 100 1100 700]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
nexttile([1 2]);
plot(theta,signal,'o','MarkerSize',4); hold on;
plot(theta,calibration.fitted,'-','LineWidth',1.5); grid on;
xlabel('Commanded relative phase \theta (rad)'); ylabel('Finite ROI signal (a.u.)');
title(sprintf('S = A + B cos(theta + delta), visibility B/A = %.4f',calibration.visibility));
legend('FFT simulation','Sinusoidal fit','Location','best');
nexttile; plot(theta,calibration.residuals,'o-'); grid on;
xlabel('\theta (rad)'); ylabel('Fit residual (a.u.)'); title('Numerical fit residual');
nexttile;
x=linspace(-1,1,301).'; g=2; b=0;
command=mod(b+g*x-calibration.delta,2*pi);
opticalSignal=scanResponse(command,optics,model);
opticalMap=(opticalSignal-calibration.A)/calibration.B;
idealMap=cos(b+g*x);
plot(x,idealMap,'-','LineWidth',1.5); hold on;
plot(x(1:10:end),opticalMap(1:10:end),'o'); grid on;
xlabel('Normalized x_n'); ylabel('x_{n+1}');
title(sprintf('Calibrated optical map, max error %.1e',max(abs(opticalMap-idealMap))));
legend('Ideal cosine','Fourier model','Location','best');
saveProjectFigure(fig,cfg.resultsDir,'07_roi_calibration');

% Repeat calibration for geometrical and radiometric changes. Exact affine
% normalization cancels A,B,delta; finite contrast magnifies measurement noise.
scenarioNames={'Baseline','Point ROI','5-by-5 ROI','11-by-11 ROI', ...
    'Amplitude ratio 0.4','Background 20/bin','Coherence 0.4'};
scenarioOptics=repmat(optics,1,numel(scenarioNames));
scenarioOptics(2).roiHalfWidth=[0 0];
scenarioOptics(3).roiHalfWidth=[2 2];
scenarioOptics(4).roiHalfWidth=[5 5];
for k=2:4, scenarioOptics(k).roiMask=[]; end
scenarioOptics(5).region2Amplitude=0.4;
scenarioOptics(6).background=20;
scenarioOptics(7).visibility=0.4;
visibilities=zeros(numel(scenarioNames),1);
contrast=zeros(size(visibilities)); noiseGain=zeros(size(visibilities));
mapErrors=zeros(size(visibilities)); scenarioCalibrations=cell(size(visibilities));
for k=1:numel(scenarioNames)
    caseOptics=scenarioOptics(k); caseModel=prepareFourierModel(caseOptics);
    caseSignal=scanResponse(theta,caseOptics,caseModel);
    fit=calibrateInterference(theta,caseSignal);
    scenarioCalibrations{k}=fit;
    visibilities(k)=fit.visibility; contrast(k)=fit.B;
    noiseGain(k)=sqrt(nnz(caseModel.roiMask))/max(fit.B,realmin);
    caseSignal=scanResponse(mod(g*x-fit.delta,2*pi),caseOptics,caseModel);
    mapErrors(k)=max(abs((caseSignal-fit.A)/max(fit.B,realmin)-idealMap));
end
fig=figure('Name','Optical robustness and contrast','Position',[100 100 1200 650]);
tiledlayout(2,1,'Padding','compact','TileSpacing','compact');
nexttile; bar(visibilities); grid on; ylabel('Visibility B/A');
xticks(1:numel(scenarioNames)); xticklabels(scenarioNames); xtickangle(15);
title('Finite ROI, beam balance, background, and mutual coherence');
nexttile; semilogy(1:numel(scenarioNames),noiseGain,'o-','LineWidth',1.5); grid on;
xticks(1:numel(scenarioNames)); xticklabels(scenarioNames); xtickangle(15);
ylabel('\sigma_x for independent unit pixel noise');
title('Read-noise amplification = sqrt(N_{ROI})/B');
saveProjectFigure(fig,cfg.resultsDir,'12_optical_robustness');

result.optics=optics; result.theta=theta; result.signal=signal;
result.calibration=calibration; result.phases=phases; result.frames=frames;
result.xFocal=model.xFocal; result.yFocal=model.yFocal; result.roiMask=model.roiMask;
result.powerRelativeErrors=powerErrors;
result.mapStates=x; result.idealMap=idealMap; result.opticalMap=opticalMap;
result.scenarioNames=scenarioNames; result.scenarioCalibrations=scenarioCalibrations;
result.scenarioTable=table(scenarioNames(:),visibilities,contrast,noiseGain,mapErrors, ...
    'VariableNames',{'Scenario','Visibility','B','ReadNoiseGain','MaxCalibratedMapError'});
save(fullfile(cfg.resultsDir,'fourier_simulation.mat'),'result');
fprintf('Fourier optics: visibility %.6f, calibration RMSE %.3g, map error %.3g.\n', ...
    calibration.visibility,calibration.rmse,max(abs(opticalMap-idealMap)));
fprintf('Maximum relative FFT power error: %.3g.\n',max(powerErrors));
disp(result.scenarioTable);
end

function signal=scanResponse(theta,optics,model)
signal=zeros(size(theta));
for k=1:numel(theta)
    [~,info]=simulateFourierCamera(model.commonPhase+theta(k)*model.mask2,optics,model);
    signal(k)=info.signal;
end
end

function outlineROI(model)
[rr,cc]=find(model.roiMask);
dx=abs(diff(model.xFocal(1:2))); dy=abs(diff(model.yFocal(1:2)));
xlo=min(model.xFocal(cc))-dx/2; xhi=max(model.xFocal(cc))+dx/2;
ylo=min(model.yFocal(rr))-dy/2; yhi=max(model.yFocal(rr))+dy/2;
plot(1e3*[xlo xhi xhi xlo xlo],1e3*[ylo ylo yhi yhi ylo],'w-','LineWidth',1.5);
end
