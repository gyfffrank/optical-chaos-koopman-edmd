function result = run_lab_preview(cfg, bench, opts)
%RUN_LAB_PREVIEW Live: four phase steps on the SLM, one frame each; proposes the ROI.
%   cfg = setupProject(); cfg.hardware.enableLive = true;
%   bench = labBenchConfig(); bench.exposure_us = 400;
%   run_lab_preview(cfg,bench);
% Shows theta = 0, pi/2, pi, 3*pi/2 on region 2, takes one full frame each and
% reports the brightest raw sample, so the exposure can be chosen. From the four
% frames it computes, per red sample, the modulation amplitude and phase, and
% proposes the ROI: the samples around the strongest modulation that reach half
% of it and swing in phase with it. Writes preview.mat, roi.mat, preview.png and
% frames.csv into the run folder. Nothing is fed back.
% Gate: errors when the window around the ROI is saturated, or when its brightest
% sample stays below opts.minPeakDN (default 1000 DN): the bench has come back
% dark before, and nothing else should run then. The files are written first.
% opts.cropHalf (48) half-size, in red samples, of the window kept around the ROI
% opts.roiSearch (20) half-size of the square searched for ROI samples
if nargin < 1 || isempty(cfg), cfg = setupProject(); end
if nargin < 2 || isempty(bench), bench = labBenchConfig(); end
if nargin < 3, opts = struct(); end
run = labRunStart(cfg,opts,'preview');
cropHalf = 48; if isfield(opts,'cropHalf'), cropHalf = opts.cropHalf; end
roiSearch = 20; if isfield(opts,'roiSearch'), roiSearch = opts.roiSearch; end
minPeak = 1000; if isfield(opts,'minPeakDN'), minPeak = opts.minPeakDN; end
bench.cropRows = []; bench.cropCols = [];
bench.logFile = fullfile(run.dir,'frames.csv');
session = openLabBench(bench,true,run.backend);
closeSession = onCleanup(@() session.close()); %#ok<NASGU>
optics = labOptics(cfg.optics,session.slmConfig,bench);
[mask2,commonPhase] = generateTwoRegionMask(optics);
safePattern = cfg.hardware.safePhase*ones(optics.gridSize);
io = createHardwareAdapter(session.callbacks,safePattern,true);
resetSlm = onCleanup(@() io.reset()); %#ok<NASGU>
options = struct('discardFrames',bench.discardFrames);
phases = [0 pi/2 pi 3*pi/2];
previousId = -Inf; frameMax = zeros(1,4);
for k = 1:4
    io.displayPhasePattern(mod(commonPhase+phases(k)*mask2,2*pi));
    if bench.settlingTime > 0, pause(bench.settlingTime); end
    [frame,info] = acquireFreshFrame(io,previousId,options);
    previousId = info.frameId;
    if k == 1, frames = zeros([size(frame) 4]); end
    frames(:,:,k) = frame;
    frameMax(k) = info.frameMaxDN;
end
% Per-sample fit of A + C*cos(theta) + D*sin(theta) from the four steps.
cosPart = (frames(:,:,1)-frames(:,:,3))/2;
sinPart = (frames(:,:,2)-frames(:,:,4))/2;
box = ones(5)/25;
cosSmooth = conv2(cosPart,box,'same'); sinSmooth = conv2(sinPart,box,'same');
modulation = hypot(cosSmooth,sinSmooth);
[peak,index] = max(modulation(:));
[row,col] = ind2sub(size(modulation),index);
peakPhase = atan2(-sinSmooth(row,col),cosSmooth(row,col));
[nr,nc] = size(modulation);
[cc,rr] = meshgrid(1:nc,1:nr);
samplePhase = atan2(-sinSmooth,cosSmooth);
inPhase = abs(angle(exp(1i*(samplePhase-peakPhase)))) < pi/3;
roiFull = abs(rr-row) <= roiSearch & abs(cc-col) <= roiSearch & ...
    modulation >= 0.5*peak & inPhase;
cropRows = [max(1,row-cropHalf) min(nr,row+cropHalf)];
cropCols = [max(1,col-cropHalf) min(nc,col+cropHalf)];
signals = zeros(4,1);
windowPeak = zeros(1,4);
for k = 1:4
    f = frames(:,:,k); signals(k) = sum(f(roiFull));
    w = f(cropRows(1):cropRows(2),cropCols(1):cropCols(2)); windowPeak(k) = max(w(:));
end
windowPeak = windowPeak+mean(bench.cameraBackground(:)); % back to raw DN
A = mean(signals); C = (signals(1)-signals(3))/2; D = (signals(2)-signals(4))/2;
roi = struct('roiMask',roiFull(cropRows(1):cropRows(2),cropCols(1):cropCols(2)), ...
    'cropRows',cropRows,'cropCols',cropCols,'center',[row col],'samples',nnz(roiFull), ...
    'frameSizeRed',[nr nc],'exposure_us',session.metadata.acquisitionParameters.exposure_us, ...
    'estimate',struct('A',A,'B',hypot(C,D),'delta',atan2(-D,C),'visibility',hypot(C,D)/max(abs(A),realmin)), ...
    'windowPeakDN',windowPeak,'frameMaxDN',frameMax,'saturationThreshold',bench.saturationThreshold, ...
    'coordinates','red-sample rows/columns of the raw buffer; roiMask is in window coordinates', ...
    'createdUtc',char(datetime('now','TimeZone','UTC')));
result = struct('roi',roi,'phases',phases,'signals',signals,'runDir',run.dir, ...
    'metadata',session.metadata,'stats',session.monitor.stats());
preview = result; preview.frames = single(frames); %#ok<STRNU>
save(fullfile(run.dir,'preview.mat'),'preview','-v7');
save(fullfile(run.dir,'roi.mat'),'roi','-v7');
fig = figure('Visible','off','Color','w','Position',[60 80 1500 360]);
tiledlayout(1,5,'TileSpacing','compact','Padding','compact');
shown = frames(cropRows(1):cropRows(2),cropCols(1):cropCols(2),:);
top = max(shown(:)); if ~(top > 0), top = 1; end
labels = {'\theta = 0','\theta = \pi/2','\theta = \pi','\theta = 3\pi/2'};
for k = 1:4
    nexttile; imagesc(shown(:,:,k)); axis image; clim([0 top]); colormap(gray(256)); hold on
    contour(double(roi.roiMask),[0.5 0.5],'Color',[.95 .55 .08],'LineWidth',1);
    title(sprintf('%s, max %d DN',labels{k},round(windowPeak(k)))); xticks([]); yticks([]);
end
nexttile; imagesc(modulation(cropRows(1):cropRows(2),cropCols(1):cropCols(2))); axis image; hold on
contour(double(roi.roiMask),[0.5 0.5],'Color',[.95 .55 .08],'LineWidth',1);
title('Modulation amplitude (DN)'); xticks([]); yticks([]);
saveProjectFigure(fig,run.dir,'preview'); close(fig);
fprintf('Exposure %g us. Brightest red sample per phase step: %s DN in the ROI window, %s DN in the whole frame (all colours); saturation counts from %g DN.\n', ...
    roi.exposure_us,mat2str(round(windowPeak)),mat2str(frameMax),bench.saturationThreshold);
fprintf('ROI proposal: %d red samples around row %d, column %d; estimated visibility %.3f, delta %.3f rad.\n', ...
    roi.samples,row,col,roi.estimate.visibility,roi.estimate.delta);
if any(frameMax >= bench.saturationThreshold) && all(windowPeak < bench.saturationThreshold)
    fprintf('LAB451 preview note: saturated samples outside the ROI window (probably the zero order); the loop ignores them.\n');
end
if any(windowPeak >= bench.saturationThreshold)
    fprintf('LAB451 preview failed: saturated in the ROI window; lower the exposure.\n');
    error('OpticalChaos:Saturation','ROI window saturated at %g us (max %g DN).',roi.exposure_us,max(windowPeak));
end
if max(windowPeak) < minPeak
    fprintf('LAB451 preview failed: brightest sample %g DN is below the %g DN gate (dark bench, wrong order, or exposure too short).\n', ...
        max(windowPeak),minPeak);
    error('OpticalChaos:BenchDark','Brightest sample %g DN is below the %g DN gate.',max(windowPeak),minPeak);
end
fprintf('LAB451 preview ok: %s\n',fullfile(run.dir,'roi.mat'));
end
