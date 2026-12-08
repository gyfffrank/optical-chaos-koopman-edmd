function result = run_lab_feedback(cfg, bench, roiFile, gains, opts)
%RUN_LAB_FEEDBACK Live: calibrate, run the feedback loop at each gain, calibrate again.
%   cfg = setupProject(); cfg.hardware.enableLive = true;
%   bench = labBenchConfig(); bench.exposure_us = 400;
%   run_lab_feedback(cfg,bench,'lab_runs/<preview run>/roi.mat',[0.5 1 1.4 1.9 2 2.5 2.6]);
% Everything happens in one MATLAB process, because the SLM window closes when
% MATLAB exits. Sequence: phase scan and fit (measured_calibration.mat); if it
% passes, one loop of cfg.virtual.iterations per gain with b = cfg.virtual.b,
% each saved at once (measured_feedback_g<gain>.mat). A, B and delta are measured
% again before every further gain, because the far field and the SLM response
% drift; each saved loop carries the calibration it used (log.calibration). A
% last phase scan (measured_calibration_after.mat) shows the drift over the run.
% Stops: a saturated frame, eight stale frames in a row, a failed calibration,
% a file named STOP in the run folder, or the PC locking. The SLM returns to
% the safe pattern each time. frames.csv has one line per captured frame and
% survives an error.
% opts.rawStride  save every n-th full raw frame under <run>/raw (default 0)
% opts.recheck    last phase scan at the end (default true)
% opts.recalibrate  phase scan before every gain after the first (default true)
% opts.settleFile settle.mat of run_lab_settle; its recommended time replaces bench.settlingTime
if nargin < 1 || isempty(cfg), cfg = setupProject(); end
if nargin < 2 || isempty(bench), bench = labBenchConfig(); end
if nargin < 4, gains = []; end
if nargin < 5, opts = struct(); end
kind = 'feedback'; if isfield(opts,'kind'), kind = opts.kind; end
recheck = ~isempty(gains); if isfield(opts,'recheck'), recheck = opts.recheck; end
recalibrate = true; if isfield(opts,'recalibrate'), recalibrate = opts.recalibrate; end
run = labRunStart(cfg,opts,kind);
if isfield(opts,'settleFile') && ~isempty(opts.settleFile)
    measured = load(opts.settleFile,'settle');
    if ~isfinite(measured.settle.recommended_s)
        error('OpticalChaos:BenchConfig','%s holds no usable settling time.',opts.settleFile);
    end
    bench.settlingTime = measured.settle.recommended_s;
end
loaded = load(roiFile,'roi'); roi = loaded.roi;
bench.cropRows = roi.cropRows; bench.cropCols = roi.cropCols;
if isempty(bench.exposure_us), bench.exposure_us = roi.exposure_us; end
bench.logFile = fullfile(run.dir,'frames.csv');
if isfield(opts,'rawStride') && opts.rawStride > 0
    bench.rawStride = opts.rawStride; bench.rawDir = fullfile(run.dir,'raw');
end
session = openLabBench(bench,true,run.backend);
closeSession = onCleanup(@() session.close()); %#ok<NASGU>
session.monitor.setRoiMask(roi.roiMask);
optics = labOptics(cfg.optics,session.slmConfig,bench);
safePattern = cfg.hardware.safePhase*ones(optics.gridSize);
io = createHardwareAdapter(session.callbacks,safePattern,true);
options = cfg.virtual;
options.enableLive = true;
options.settlingTime = bench.settlingTime;
options.discardFrames = bench.discardFrames;
options.stopRequested = @() isfile(fullfile(run.dir,'STOP')) || labGuard('locked');
scan = cfg.calibration; scan.roiMask = roi.roiMask;

started = tic;
calibration = scanAndFit(io,optics,options,scan,session,roi);
save(fullfile(run.dir,'measured_calibration.mat'),'calibration','-v7');
plotCalibration(calibration,run.dir,'calibration');
noise = repeatNoise(calibration);
fprintf('Settling time %.3f s, exposure %g us.\n',bench.settlingTime,session.metadata.acquisitionParameters.exposure_us);
fprintf('Calibration: A=%.5g, B=%.5g, delta=%.4f rad, visibility %.3f, residual %.3f, repeat noise in x %.4f, passed=%d (%.0f s)\n', ...
    calibration.A,calibration.B,calibration.delta,calibration.visibility, ...
    calibration.relativeResidual,noise,calibration.passed,toc(started));
result = struct('runDir',run.dir,'calibration',calibration,'gains',gains(:).', ...
    'completed',zeros(1,numel(gains)),'files',{{}},'stopped','');
if ~calibration.passed
    reasons = strjoin(calibration.failureReasons,' ');
    fprintf('LAB451 %s failed: calibration did not pass: %s\n',kind,reasons);
    if ~isempty(gains), error('OpticalChaos:InvalidCalibration','Calibration failed: %s',reasons); end
    return
end
current = calibration;
for k = 1:numel(gains)
    options.g = gains(k);
    t0 = tic;
    if k > 1 && recalibrate
        current = scanAndFit(io,optics,options,scan,session,roi);
        fprintf('Scan before g=%.3f: B=%.5g, delta=%.4f rad, passed=%d\n', ...
            gains(k),current.B,current.delta,current.passed);
        if ~current.passed
            result.stopped = sprintf('calibration before g=%.3f failed: %s',gains(k), ...
                strjoin(current.failureReasons,' '));
            fprintf('LAB451 %s stopped: %s\n',kind,result.stopped);
            break
        end
    end
    log = runFeedbackLoop(io,optics,current,options);
    log.options = rmfield(log.options,'stopRequested');
    log.metadata = session.metadata; log.roi = roi; log.g = gains(k);
    name = sprintf('measured_feedback_g%s.mat',strrep(sprintf('%.3f',gains(k)),'.','p'));
    save(fullfile(run.dir,name),'log','-v7');
    result.completed(k) = log.completedIterations; result.files{end+1} = name;
    fprintf('g=%.3f: %d of %d iterations in %.0f s, x in [%.3f, %.3f], %d frames discarded\n', ...
        gains(k),log.completedIterations,options.iterations,toc(t0), ...
        min([log.x; NaN]),max([log.x; NaN]),sum(log.discarded));
    if log.completedIterations < options.iterations
        result.stopped = 'stop requested (STOP file or locked PC)';
        fprintf('LAB451 %s stopped at g=%.3f: %s\n',kind,gains(k),result.stopped);
        break
    end
end
if recheck && isempty(result.stopped)
    after = scanAndFit(io,optics,options,scan,session,roi);
    save(fullfile(run.dir,'measured_calibration_after.mat'),'after','-v7');
    plotCalibration(after,run.dir,'calibration_after');
    result.calibrationAfter = after;
    fprintf('Second scan: delta moved %.4f rad, B changed %.2f %%, A changed %.2f %%, passed=%d\n', ...
        angle(exp(1i*(after.delta-calibration.delta))),100*(after.B/calibration.B-1), ...
        100*(after.A/calibration.A-1),after.passed);
end
result.stats = session.monitor.stats();
summary = rmfield(result,'calibration'); %#ok<NASGU>
save(fullfile(run.dir,'run_summary.mat'),'summary','-v7');
fprintf('LAB451 %s ok %.0f s: %s\n',kind,toc(started),run.dir);
end

function calibration = scanAndFit(io,optics,options,scan,session,roi)
calibration = runCalibration(io,optics,options,scan);
calibration.virtualOptions = rmfield(calibration.virtualOptions,'stopRequested');
metadata = session.metadata;
metadata.cameraROIMask = roi.roiMask;
metadata.A = calibration.A; metadata.B = calibration.B; metadata.delta = calibration.delta;
metadata.passed = calibration.passed; metadata.isSimulation = false;
calibration.metadata = metadata;
calibration.roi = roi;
end

function noise = repeatNoise(calibration)
% Scatter between repeated frames at the same phase, in units of x.
noise = NaN;
if size(calibration.signalRepeats,2) > 1
    noise = sqrt(mean(var(calibration.signalRepeats,0,2)))/max(calibration.B,realmin);
end
end

function plotCalibration(calibration,folder,name)
fig = figure('Visible','off','Color','w','Position',[100 100 1050 400]);
tiledlayout(1,2);
nexttile; plot(calibration.theta,calibration.signalRepeats,'.','Color',[.6 .6 .6]); hold on
plot(calibration.theta,calibration.A+calibration.B*cos(calibration.theta+calibration.delta),'-','LineWidth',1.2);
xlabel('Relative phase \theta (rad)'); ylabel('ROI signal (DN)'); grid on
title(sprintf('Visibility %.3f; passed=%d',calibration.visibility,calibration.passed));
nexttile; plot(calibration.theta,calibration.residuals,'o-'); grid on
xlabel('Relative phase \theta (rad)'); ylabel('Fit residual (DN)');
saveProjectFigure(fig,folder,name); close(fig);
end
