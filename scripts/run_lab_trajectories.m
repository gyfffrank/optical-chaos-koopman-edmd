function result = run_lab_trajectories(cfg, bench, roiFile, plan, opts)
%RUN_LAB_TRAJECTORIES Live: many short feedback trajectories per gain.
%   plan = labTrajectoryPlan('sweep',linspace(1,2.8,61),150);
%   run_lab_trajectories(cfg,bench,'lab_runs/<preview run>/roi.mat',plan,opts);
% plan is a struct array, one element per gain, with fields
%   g           feedback gain
%   starts      start phases q0 in rad, one per distinct start
%   repeats     how many times each start is run
%   iterations  steps per trajectory
% Three experiments use it (see labTrajectoryPlan):
%   sweep     one trajectory per gain on a fine gain grid: measured bifurcation diagram
%   replicas  the same start many times: growth of the spread between repeats
%   seeds     many different starts: transients and data for EDMD
% Sequence, in one MATLAB process: phase scan and fit; for each gain, every
% trajectory through runFeedbackLoop with b = cfg.virtual.b; a last phase scan.
% A new phase scan is taken before a gain when opts.rescanEvery gains have
% passed, and before any trajectory when opts.rescanAfter_s seconds have
% passed since the last scan. Every trajectory records the scan it used.
% One file per gain, written when that gain ends: trajectories_g<gain>.mat with
% the struct "data" (x, q, signal, timestamp as iterations-by-trajectories).
% Stops as run_lab_feedback does: a saturated frame, eight stale frames in a
% row, a failed scan, a file named STOP in the run folder, or the PC locking.
% opts.rescanEvery    gains between phase scans (default 5)
% opts.rescanAfter_s  longest time on one scan (default 900)
% opts.settleFile     settle.mat of run_lab_settle; replaces bench.settlingTime
% opts.kind           label for the log lines (default 'trajectories')
if nargin < 1 || isempty(cfg), cfg = setupProject(); end
if nargin < 2 || isempty(bench), bench = labBenchConfig(); end
if nargin < 5, opts = struct(); end
kind = 'trajectories'; if isfield(opts,'kind'), kind = opts.kind; end
rescanEvery = 5; if isfield(opts,'rescanEvery'), rescanEvery = opts.rescanEvery; end
rescanAfter = 900; if isfield(opts,'rescanAfter_s'), rescanAfter = opts.rescanAfter_s; end
validatePlan(plan);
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
options.rawFrameStride = 0;
options.stopRequested = @() isfile(fullfile(run.dir,'STOP')) || labGuard('locked');
scan = cfg.calibration; scan.roiMask = roi.roiMask;

started = tic;
nSteps = sum(arrayfun(@(p) numel(p.starts)*p.repeats*p.iterations,plan));
fprintf('Plan: %d gains, %d trajectories, %d loop steps. Settling time %.3f s, exposure %g us.\n', ...
    numel(plan),sum(arrayfun(@(p) numel(p.starts)*p.repeats,plan)),nSteps, ...
    bench.settlingTime,session.metadata.acquisitionParameters.exposure_us);
current = scanAndFit(io,optics,options,scan,session,roi);
scanClock = tic; gainsOnScan = 0;
calibration = current;
save(fullfile(run.dir,'measured_calibration.mat'),'calibration','-v7');
fprintf('Calibration: A=%.5g, B=%.5g, delta=%.4f rad, visibility %.3f, residual %.3f, passed=%d\n', ...
    current.A,current.B,current.delta,current.visibility,current.relativeResidual,current.passed);
result = struct('runDir',run.dir,'calibration',current,'plan',plan,'files',{{}}, ...
    'completed',zeros(1,numel(plan)),'scans',1,'stopped','');
if ~current.passed
    reasons = strjoin(current.failureReasons,' ');
    fprintf('LAB451 %s failed: calibration did not pass: %s\n',kind,reasons);
    error('OpticalChaos:InvalidCalibration','Calibration failed: %s',reasons);
end
for k = 1:numel(plan)
    p = plan(k); t0 = tic;
    nTraj = numel(p.starts)*p.repeats;
    data = struct('g',p.g,'b',options.b,'starts',p.starts(:).','repeats',p.repeats, ...
        'iterations',p.iterations,'x',nan(p.iterations,nTraj),'q',nan(p.iterations,nTraj), ...
        'signal',nan(p.iterations,nTraj),'timestamp',nan(p.iterations,nTraj), ...
        'frameId',nan(p.iterations,nTraj),'discarded',zeros(1,nTraj), ...
        'startIndex',zeros(1,nTraj),'repeatIndex',zeros(1,nTraj), ...
        'completed',zeros(1,nTraj),'calibrationIndex',zeros(1,nTraj), ...
        'calibrations',{{}},'scanNumbers',[],'metadata',session.metadata,'roi',roi,'isSimulation',false);
    options.g = p.g; options.iterations = p.iterations;
    j = 0;
    % Repeats are interleaved over the starts, so slow drift does not line up with a start.
    for r = 1:p.repeats
        for s = 1:numel(p.starts)
            due = (j == 0 && gainsOnScan >= rescanEvery) || toc(scanClock) > rescanAfter;
            if due
                current = scanAndFit(io,optics,options,scan,session,roi);
                scanClock = tic; gainsOnScan = 0; result.scans = result.scans+1;
                fprintf('Scan at g=%.3f: A=%.5g, B=%.5g, delta=%.4f rad, passed=%d\n', ...
                    p.g,current.A,current.B,current.delta,current.passed);
                if ~current.passed
                    result.stopped = sprintf('phase scan at g=%.3f failed: %s',p.g, ...
                        strjoin(current.failureReasons,' '));
                    break
                end
            end
            if isempty(data.calibrations) || data.scanNumbers(end) ~= result.scans
                data.calibrations{end+1} = current; data.scanNumbers(end+1) = result.scans;
            end
            options.q0 = p.starts(s);
            log = runFeedbackLoop(io,optics,current,options);
            j = j+1; n = log.completedIterations;
            data.x(1:n,j) = log.x; data.q(1:n,j) = log.q; data.signal(1:n,j) = log.signal;
            data.timestamp(1:n,j) = log.timestamp; data.frameId(1:n,j) = log.frameId;
            data.discarded(j) = sum(log.discarded);
            data.startIndex(j) = s; data.repeatIndex(j) = r; data.completed(j) = n;
            data.calibrationIndex(j) = numel(data.calibrations);
            if n < p.iterations
                result.stopped = 'stop requested (STOP file or locked PC)';
                break
            end
        end
        if ~isempty(result.stopped), break; end
    end
    gainsOnScan = gainsOnScan+1;
    name = sprintf('trajectories_g%s.mat',strrep(sprintf('%.3f',p.g),'.','p'));
    save(fullfile(run.dir,name),'data','-v7');
    result.files{end+1} = name; result.completed(k) = sum(data.completed);
    values = data.x(~isnan(data.x));
    fprintf('g=%.3f: %d of %d trajectories, %d steps in %.0f s, x in [%.3f, %.3f], %d frames discarded\n', ...
        p.g,nnz(data.completed == p.iterations),nTraj,sum(data.completed),toc(t0), ...
        min([values; NaN]),max([values; NaN]),sum(data.discarded));
    if ~isempty(result.stopped)
        fprintf('LAB451 %s stopped at g=%.3f: %s\n',kind,p.g,result.stopped);
        break
    end
end
if isempty(result.stopped)
    after = scanAndFit(io,optics,options,scan,session,roi);
    save(fullfile(run.dir,'measured_calibration_after.mat'),'after','-v7');
    result.calibrationAfter = after;
    fprintf('Last scan: delta moved %.4f rad, B changed %.2f %%, A changed %.2f %% since the scan before, passed=%d\n', ...
        angle(exp(1i*(after.delta-current.delta))),100*(after.B/current.B-1), ...
        100*(after.A/current.A-1),after.passed);
end
result.stats = session.monitor.stats();
summary = rmfield(result,'calibration'); %#ok<NASGU>
save(fullfile(run.dir,'run_summary.mat'),'summary','-v7');
fprintf('LAB451 %s ok %.0f s: %s\n',kind,toc(started),run.dir);
end

function validatePlan(plan)
if ~isstruct(plan) || isempty(plan) || ~all(isfield(plan,{'g','starts','repeats','iterations'}))
    error('OpticalChaos:TrajectoryPlan','plan needs the fields g, starts, repeats, iterations.');
end
for k = 1:numel(plan)
    p = plan(k);
    validateattributes(p.g,{'numeric'},{'scalar','real','finite'});
    validateattributes(p.starts,{'numeric'},{'vector','real','finite','nonempty'});
    validateattributes(p.repeats,{'numeric'},{'scalar','integer','positive'});
    validateattributes(p.iterations,{'numeric'},{'scalar','integer','>=',2});
end
labels = arrayfun(@(p) sprintf('%.3f',p.g),plan,'UniformOutput',false);
if numel(unique(labels)) < numel(labels)
    error('OpticalChaos:TrajectoryPlan','Each gain may appear once in a plan (gains are told apart to 0.001).');
end
end

function calibration = scanAndFit(io,optics,options,scan,session,roi)
calibration = runCalibration(io,optics,options,scan);
calibration.virtualOptions = rmfield(calibration.virtualOptions,'stopRequested');
metadata = session.metadata;
metadata.cameraROIMask = roi.roiMask;
metadata.A = calibration.A; metadata.B = calibration.B; metadata.delta = calibration.delta;
metadata.passed = calibration.passed; metadata.isSimulation = false;
calibration.metadata = metadata;
end
