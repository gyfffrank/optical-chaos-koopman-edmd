function settle = run_lab_settle(cfg, bench, roiFile, opts)
%RUN_LAB_SETTLE Live: measure how long the SLM needs after a new pattern (show, wait, grab).
%   run_lab_settle(cfg,bench,'lab_runs/<preview run>/roi.mat')
% Alternates between the dark-fringe and the bright-fringe phase of the ROI. After
% each switch it waits one of the delays, takes a frame and sums the ROI. The
% settled fraction is the ROI signal relative to the two levels reached at the
% longest delay. The recommended settling time is 1.5 times the shortest delay
% from which both directions stay within opts.tolerance (0.03) of settled,
% rounded up to 0.05 s. Writes settle.mat and settle.png. The delay counts from
% the return of the display call; the camera adds its own trigger latency.
% opts.delays  (s) default [0 0.02 0.05 0.1 0.15 0.2 0.3 0.5 0.8]
% opts.repeats default 5        opts.hold (s) time held before each switch, default 1
if nargin < 1 || isempty(cfg), cfg = setupProject(); end
if nargin < 2 || isempty(bench), bench = labBenchConfig(); end
if nargin < 4, opts = struct(); end
delays = [0 0.02 0.05 0.1 0.15 0.2 0.3 0.5 0.8]; if isfield(opts,'delays'), delays = opts.delays; end
repeats = 5; if isfield(opts,'repeats'), repeats = opts.repeats; end
hold_s = 1; if isfield(opts,'hold'), hold_s = opts.hold; end
tolerance = 0.03; if isfield(opts,'tolerance'), tolerance = opts.tolerance; end
delays = sort(delays(:).');
run = labRunStart(cfg,opts,'settle');
loaded = load(roiFile,'roi'); roi = loaded.roi;
bench.cropRows = roi.cropRows; bench.cropCols = roi.cropCols;
if isempty(bench.exposure_us), bench.exposure_us = roi.exposure_us; end
bench.settlingTime = 0; % this run measures it; the freshness rule on timing is off
bench.logFile = fullfile(run.dir,'frames.csv');
session = openLabBench(bench,true,run.backend);
closeSession = onCleanup(@() session.close()); %#ok<NASGU>
session.monitor.setRoiMask(roi.roiMask);
optics = labOptics(cfg.optics,session.slmConfig,bench);
[mask2,commonPhase] = generateTwoRegionMask(optics);
io = createHardwareAdapter(session.callbacks,cfg.hardware.safePhase*ones(optics.gridSize),true);
resetSlm = onCleanup(@() io.reset()); %#ok<NASGU>
bright = mod(commonPhase+mod(-roi.estimate.delta,2*pi)*mask2,2*pi);
dark = mod(commonPhase+mod(pi-roi.estimate.delta,2*pi)*mask2,2*pi);
patterns = {dark,bright};
signal = zeros(numel(delays),repeats,2); % (:,:,1) dark->bright, (:,:,2) bright->dark
latency = zeros(numel(delays),repeats,2); saturated = false;
for r = 1:repeats
    for d = 1:numel(delays)
        for direction = 1:2
            io.displayPhasePattern(patterns{direction}); pause(hold_s);
            io.displayPhasePattern(patterns{3-direction});
            if delays(d) > 0, pause(delays(d)); end
            t0 = tic;
            [frame,info] = io.captureCameraFrame();
            latency(d,r,direction) = toc(t0);
            signal(d,r,direction) = sum(frame(roi.roiMask));
            saturated = saturated || info.saturated;
        end
    end
end
up = mean(signal(:,:,1),2); down = mean(signal(:,:,2),2);
high = up(end); low = down(end);
fractionUp = (up-low)/(high-low); fractionDown = (high-down)/(high-low);
settledFrom = abs(fractionUp-1) <= tolerance & abs(fractionDown-1) <= tolerance;
first = find(~settledFrom,1,'last')+1; if isempty(first), first = 1; end
recommended = NaN;
contrast = (high-low)/max(high+low,realmin);
if first < numel(delays) && contrast > 0.05 && ~saturated
    recommended = max(0.05,ceil(1.5*delays(first)/0.05)*0.05);
end
settle = struct('delays_s',delays,'signal',signal,'fractionUp',fractionUp, ...
    'fractionDown',fractionDown,'tolerance',tolerance,'settledDelay_s',delays(min(first,end)), ...
    'recommended_s',recommended,'captureLatency_s',mean(latency(:)),'contrast',contrast, ...
    'saturated',saturated,'hold_s',hold_s,'metadata',session.metadata,'roi',roi, ...
    'createdUtc',char(datetime('now','TimeZone','UTC')));
save(fullfile(run.dir,'settle.mat'),'settle','-v7');
fig = figure('Visible','off','Color','w','Position',[100 100 700 400]);
plot(delays,fractionUp,'o-',delays,fractionDown,'s-'); hold on; grid on
plot(delays([1 end]),[1 1]*(1-tolerance),'k:',delays([1 end]),[1 1]*(1+tolerance),'k:');
xlabel('Delay after the display call (s)'); ylabel('Settled fraction of the ROI signal');
legend('dark to bright','bright to dark','Location','southeast');
saveProjectFigure(fig,run.dir,'settle'); close(fig);
fprintf('Settled fraction, dark to bright: %s\n',mat2str(round(fractionUp.',3)));
fprintf('Settled fraction, bright to dark: %s\n',mat2str(round(fractionDown.',3)));
fprintf('Delays (s): %s; one capture call takes %.3f s; fringe contrast %.3f.\n', ...
    mat2str(delays),settle.captureLatency_s,contrast);
if ~isfinite(recommended)
    fprintf('LAB451 settle failed: no settled plateau (contrast %.3f, saturated=%d, last unsettled delay %.2f s).\n', ...
        contrast,saturated,delays(min(first,end)));
    error('OpticalChaos:Settle','No settled plateau within %.2f s.',delays(end));
end
fprintf('LAB451 settle ok: settled from %.2f s, recommended settling time %.2f s (%s)\n', ...
    settle.settledDelay_s,recommended,fullfile(run.dir,'settle.mat'));
end
