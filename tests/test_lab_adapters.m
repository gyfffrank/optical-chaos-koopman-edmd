function tests = test_lab_adapters
%TEST_LAB_ADAPTERS Live adapters and lab scripts against a mock bench (no hardware).
% The mock stands in for the PHYS-410 functions: it converts the displayed phase
% to gray levels as optics.display does, and returns synthetic raw Bayer frames
% whose red spot follows 1 + V*cos(theta + delta0).
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fileparts(fileparts(mfilename('fullpath'))));
cfg = setupProject();
cfg.virtual.iterations = 60; cfg.virtual.rawFrameStride = 20;
cfg.calibration.phaseCount = 17; cfg.calibration.framesPerPhase = 2;
bench = labBenchConfig();
bench.exposure_us = 400; bench.settlingTime = 0;
testCase.TestData.cfg = cfg;
testCase.TestData.bench = bench;
testCase.TestData.folder = tempname; mkdir(testCase.TestData.folder);
end

function teardownOnce(testCase)
if isfolder(testCase.TestData.folder), rmdir(testCase.TestData.folder,'s'); end
end

function testLiveIsOffByDefault(testCase)
cfg = setupProject(); bench = testCase.TestData.bench;
verifyFalse(testCase,cfg.hardware.enableLive);
[backend,spy] = mockBench(cfg,bench,struct());
opts = struct('backend',backend,'runDir',fullfile(testCase.TestData.folder,'off'));
verifyError(testCase,@() run_lab_preview(cfg,bench,opts),'OpticalChaos:LiveDisabled');
verifyError(testCase,@() run_lab_feedback(cfg,bench,'none.mat',1.4,opts),'OpticalChaos:LiveDisabled');
verifyError(testCase,@() openLabBench(bench,false,backend),'OpticalChaos:LiveDisabled');
state = spy();
verifyEqual(testCase,[state.inits state.displays state.captures],[0 0 0]);
verifyFalse(testCase,isfolder(opts.runDir));
end

function testExposureMustBeSet(testCase)
bench = testCase.TestData.bench; bench.exposure_us = [];
[backend,spy] = mockBench(testCase.TestData.cfg,bench,struct());
verifyError(testCase,@() openLabBench(bench,true,backend),'OpticalChaos:BenchConfig');
state = spy(); verifyEqual(testCase,state.inits,0);
end

function testRejectedCameraSettingsCloseCamera(testCase)
bench = testCase.TestData.bench;
[backend,spy] = mockBench(testCase.TestData.cfg,bench,struct('exposureFactor',0.5));
verifyError(testCase,@() openLabBench(bench,true,backend),'OpticalChaos:BenchConfig');
state = spy(); verifyEqual(testCase,[state.inits state.cameraCloses],[1 1]);
end

function testDisplayUsesPanelSizeAndLut(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
[backend,spy] = mockBench(cfg,bench,struct());
session = openLabBench(bench,true,backend);
closer = onCleanup(@() session.close()); %#ok<NASGU>
panel = session.metadata.slmPixelDimensions;
verifyEqual(testCase,panel,[24 32]);
verifyError(testCase,@() session.callbacks.display(zeros(96,128)),'OpticalChaos:SlmSize');
session.callbacks.display(7*ones(panel)); % wrapped into [0,2*pi)
state = spy();
verifyEqual(testCase,state.displays,1);
verifyEqual(testCase,double(state.gray(1)),double(uint8(mod(7,2*pi)/(2*pi)*196)));
verifyLessThanOrEqual(testCase,double(max(state.gray(:))),196);
lut = session.metadata.phaseToGrayscaleLUT;
verifyEqual(testCase,lut.modMaxGray,196);
verifyEqual(testCase,session.metadata.wavelength,632e-9);
end

function testActiveRegionZeroesOutside(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
bench.activeRegion = false(24,32); bench.activeRegion(5:20,5:28) = true;
[backend,spy] = mockBench(cfg,bench,struct());
session = openLabBench(bench,true,backend);
closer = onCleanup(@() session.close()); %#ok<NASGU>
session.callbacks.display(pi*ones(24,32));
state = spy();
verifyTrue(testCase,all(state.gray(~bench.activeRegion)==0));
verifyTrue(testCase,all(state.gray(bench.activeRegion)==98));
end

function testCaptureMetadataRedSitesAndCrop(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
bench.cropRows = [5 16]; bench.cropCols = [9 22]; bench.cameraBackground = 20;
[backend,spy] = mockBench(cfg,bench,struct());
session = openLabBench(bench,true,backend);
closer = onCleanup(@() session.close()); %#ok<NASGU>
session.callbacks.display(zeros(24,32));
before = posixtime(datetime('now','TimeZone','UTC'));
[frame,info] = session.callbacks.capture();
state = spy(); % the raw buffer behind the first frame
[~,second] = session.callbacks.capture();
red = double(state.lastRaw(2:2:end,2:2:end));
verifyEqual(testCase,frame-0,red(5:16,9:22)-20);
verifySize(testCase,frame,[12 14]);
verifyClass(testCase,frame,'double');
verifyTrue(testCase,all(isfield(info,{'frameId','timestamp','stale','saturated'})));
verifyEqual(testCase,[info.frameId second.frameId],[1 2]);
verifyGreaterThanOrEqual(testCase,info.timestamp,before-1);
verifyLessThan(testCase,info.timestamp,before+60);
verifyFalse(testCase,info.stale); verifyFalse(testCase,info.saturated);
verifyEqual(testCase,session.metadata.acquisitionParameters.exposure_us,392);
end

function testSaturationFromRawSamplesInsideWindow(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
bench.cropRows = [5 16]; bench.cropCols = [9 22];
bench.cameraBackground = 3000; % must not hide saturation
[backend,~] = mockBench(cfg,bench,struct('hotRaw',[20 30 3950]));
session = openLabBench(bench,true,backend);
session.callbacks.display(zeros(24,32));
[~,info] = session.callbacks.capture();
session.close();
verifyTrue(testCase,info.saturated);
verifyEqual(testCase,info.windowMaxDN,3950);
% A bright sample outside the window is reported but does not stop the loop.
[backend,~] = mockBench(cfg,bench,struct('hotRaw',[2 2 4095]));
session = openLabBench(bench,true,backend);
session.callbacks.display(zeros(24,32));
[~,info] = session.callbacks.capture();
session.close();
verifyFalse(testCase,info.saturated);
verifyEqual(testCase,info.frameMaxDN,4095);
end

function testRepeatedBufferIsStale(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct('noise',0));
session = openLabBench(bench,true,backend);
closer = onCleanup(@() session.close()); %#ok<NASGU>
session.callbacks.display(zeros(24,32));
[~,first] = session.callbacks.capture();
[~,second] = session.callbacks.capture();
verifyFalse(testCase,first.stale);
verifyTrue(testCase,second.stale);
verifySubstring(testCase,second.staleReason,'identical');
io = createHardwareAdapter(session.callbacks,zeros(24,32),true);
options = struct('discardFrames',0);
verifyError(testCase,@() acquireFreshFrame(io,-Inf,options),'OpticalChaos:StaleFrame');
end

function testTriggerBeforeSettlingIsStale(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
bench.settlingTime = 0.2;
[backend,~] = mockBench(cfg,bench,struct());
session = openLabBench(bench,true,backend);
closer = onCleanup(@() session.close()); %#ok<NASGU>
session.callbacks.display(zeros(24,32));
[~,early] = session.callbacks.capture();
pause(0.25);
[~,late] = session.callbacks.capture();
verifyTrue(testCase,early.stale);
verifySubstring(testCase,early.staleReason,'settling');
verifyFalse(testCase,late.stale);
verifyGreaterThan(testCase,late.frameId,early.frameId);
end

function testLabGratingMatchesPhys410Convention(testCase)
cfg = testCase.TestData.cfg; bench = testCase.TestData.bench;
slm = mockSlmConfig();
optics = labOptics(cfg.optics,slm,bench);
[~,common] = generateTwoRegionMask(optics);
% PHYS-410 optics.coordinates and optics.grating, written out.
H = slm.slmResH; V = slm.slmResV; px = slm.slmPixelSize;
[X,Y] = meshgrid((-H/2+1:H/2)*px,fliplr(-V/2:V/2-1)*px);
G = 2*pi*(X*slm.grating.nx/(H*px)+Y*slm.grating.ny/(V*px));
difference = exp(1i*(common-G));
verifyEqual(testCase,difference,difference(1)*ones(V,H),'AbsTol',1e-9);
verifyEqual(testCase,optics.gridSize,[V H]);
verifyEqual(testCase,optics.pixelPitch,[px px]);
bench.useLabGrating = false;
optics = labOptics(cfg.optics,slm,bench);
verifyEqual(testCase,optics.gratingCycles,[0 0]);
end

function testSplitOffsetMovesBoundary(testCase)
optics = defaultOpticsConfig(); optics.gridSize = [6 10];
base = generateTwoRegionMask(optics);
optics.regionSplitOffset = 2;
moved = generateTwoRegionMask(optics);
verifyEqual(testCase,find(base(1,:),1),6);
verifyEqual(testCase,find(moved(1,:),1),8);
end

function testPreviewCalibrationAndFeedback(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
delta0 = 0.6;
[backend,spy] = mockBench(cfg,bench,struct('delta0',delta0));
previewDir = fullfile(testCase.TestData.folder,'preview');
preview = run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
roiFile = fullfile(previewDir,'roi.mat');
verifyTrue(testCase,isfile(roiFile));
verifyTrue(testCase,isfile(fullfile(previewDir,'preview.png')));
verifyEqual(testCase,preview.roi.center,[11 15]);
verifyEqual(testCase,preview.roi.estimate.delta,delta0,'AbsTol',0.05);
verifyGreaterThan(testCase,preview.roi.samples,3);
verifySize(testCase,preview.roi.roiMask,[13 13]);
state = spy();
verifyEqual(testCase,[state.cameraCloses state.displayCloses],[1 1]);
verifyTrue(testCase,all(state.gray(:)==0)); % safe pattern restored

[backend,spy] = mockBench(cfg,bench,struct('delta0',delta0));
runDir = fullfile(testCase.TestData.folder,'feedback');
opts = struct('backend',backend,'runDir',runDir,'rawStride',50);
result = run_lab_feedback(cfg,bench,roiFile,[1.4 2],opts);
cal = result.calibration;
verifyTrue(testCase,cal.passed);
verifyFalse(testCase,cal.isSimulation);
verifyEqual(testCase,cal.delta,delta0,'AbsTol',0.03);
verifyEqual(testCase,cal.metadata.cameraROIMask,preview.roi.roiMask);
verifyEqual(testCase,result.completed,[60 60]);
for name = {'measured_calibration.mat','measured_calibration_after.mat', ...
        'measured_feedback_g1p400.mat','measured_feedback_g2p000.mat', ...
        'calibration.png','frames.csv','run_summary.mat'}
    verifyTrue(testCase,isfile(fullfile(runDir,name{1})),name{1});
end
saved = load(fullfile(runDir,'measured_feedback_g1p400.mat'));
log = saved.log;
verifyFalse(testCase,log.isSimulation);
verifyFalse(testCase,isfield(log.options,'stopRequested'));
verifyEqual(testCase,log.x(2:end),cos(log.options.b+1.4*log.x(1:end-1)),'AbsTol',0.06);
verifyTrue(testCase,all(diff(log.frameId)>0));
verifyTrue(testCase,all(diff(log.timestamp)>=0));
state = spy();
lines = readlines(fullfile(runDir,'frames.csv'));
lines = lines(strlength(lines)>0);
verifyEqual(testCase,numel(lines),state.captures+1);
verifyEqual(testCase,numel(dir(fullfile(runDir,'raw','raw_*.mat'))),result.stats.rawSaved);
verifyGreaterThan(testCase,result.stats.rawSaved,0);
verifyEqual(testCase,[state.cameraCloses state.displayCloses],[1 1]);
verifyTrue(testCase,all(state.gray(:)==0));
verifyEqual(testCase,angle(exp(1i*(result.calibrationAfter.delta-cal.delta))),0,'AbsTol',0.03);
end

function testSaturationStopsRunAndRestoresSafePattern(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct());
previewDir = fullfile(testCase.TestData.folder,'preview_sat');
run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
% The mock saturates after 80 captures: calibration (34 frames) passes, the loop stops.
[backend,spy] = mockBench(cfg,bench,struct('saturateAfter',80));
runDir = fullfile(testCase.TestData.folder,'feedback_sat');
opts = struct('backend',backend,'runDir',runDir);
verifyError(testCase,@() run_lab_feedback(cfg,bench,fullfile(previewDir,'roi.mat'),1.4,opts), ...
    'OpticalChaos:Saturation');
state = spy();
verifyEqual(testCase,state.captures,81);
verifyTrue(testCase,all(state.gray(:)==0));
verifyEqual(testCase,[state.cameraCloses state.displayCloses],[1 1]);
verifyTrue(testCase,isfile(fullfile(runDir,'measured_calibration.mat')));
lines = readlines(fullfile(runDir,'frames.csv')); lines = lines(strlength(lines)>0);
verifyEqual(testCase,numel(lines),82);
end

function testFailedCalibrationBlocksFeedback(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct());
previewDir = fullfile(testCase.TestData.folder,'preview_flat');
run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
[backend,spy] = mockBench(cfg,bench,struct('visibility',0));
cfg.calibration.minVisibility = 0.05;
opts = struct('backend',backend,'runDir',fullfile(testCase.TestData.folder,'feedback_flat'));
verifyError(testCase,@() run_lab_feedback(cfg,bench,fullfile(previewDir,'roi.mat'),1.4,opts), ...
    'OpticalChaos:InvalidCalibration');
state = spy();
verifyEqual(testCase,state.captures,34); % the scan only; no loop frame
opts.runDir = fullfile(testCase.TestData.folder,'calibration_flat');
[backend,~] = mockBench(cfg,bench,struct('visibility',0));
opts.backend = backend;
result = run_lab_calibration(cfg,bench,fullfile(previewDir,'roi.mat'),opts);
verifyFalse(testCase,result.calibration.passed);
end

function testStopFileEndsLoopSafely(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct());
previewDir = fullfile(testCase.TestData.folder,'preview_stop');
run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
runDir = fullfile(testCase.TestData.folder,'feedback_stop'); mkdir(runDir);
fclose(fopen(fullfile(runDir,'STOP'),'w'));
[backend,spy] = mockBench(cfg,bench,struct());
result = run_lab_feedback(cfg,bench,fullfile(previewDir,'roi.mat'),[1.4 2], ...
    struct('backend',backend,'runDir',runDir));
verifyEqual(testCase,result.completed,[0 0]);
verifyNotEmpty(testCase,result.stopped);
state = spy();
verifyEqual(testCase,state.captures,34);
verifyTrue(testCase,all(state.gray(:)==0));
end

function testPreviewGateDarkAndSaturated(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,spy] = mockBench(cfg,bench,struct('peakDN',300));
opts = struct('backend',backend,'runDir',fullfile(testCase.TestData.folder,'preview_dark'),'cropHalf',6);
verifyError(testCase,@() run_lab_preview(cfg,bench,opts),'OpticalChaos:BenchDark');
verifyTrue(testCase,isfile(fullfile(opts.runDir,'preview.mat')));
state = spy(); verifyTrue(testCase,all(state.gray(:)==0));
[backend,~] = mockBench(cfg,bench,struct('peakDN',5000));
opts.backend = backend; opts.runDir = fullfile(testCase.TestData.folder,'preview_bright');
verifyError(testCase,@() run_lab_preview(cfg,bench,opts),'OpticalChaos:Saturation');
end

function testSettleMeasurement(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct());
previewDir = fullfile(testCase.TestData.folder,'preview_settle');
run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
roiFile = fullfile(previewDir,'roi.mat');
opts = struct('delays',[0 0.05 0.15 0.3 0.5],'repeats',2,'hold',0.3);
% An SLM that responds at once: the shortest recommendation, 0.05 s.
[backend,spy] = mockBench(cfg,bench,struct());
opts.backend = backend; opts.runDir = fullfile(testCase.TestData.folder,'settle_fast');
fast = run_lab_settle(cfg,bench,roiFile,opts);
verifyEqual(testCase,fast.recommended_s,0.05,'AbsTol',1e-12);
verifyEqual(testCase,fast.fractionUp(1),1,'AbsTol',0.03);
verifyGreaterThan(testCase,fast.contrast,0.5);
state = spy(); verifyTrue(testCase,all(state.gray(:)==0));
% A response with a 60 ms time constant: unsettled at 0 and 0.05 s, settled by 0.3 s.
[backend,~] = mockBench(cfg,bench,struct('settleTau',0.06));
opts.backend = backend; opts.runDir = fullfile(testCase.TestData.folder,'settle_slow');
slow = run_lab_settle(cfg,bench,roiFile,opts);
verifyLessThan(testCase,slow.fractionUp(1),0.9);
verifyGreaterThanOrEqual(testCase,slow.recommended_s,0.2);
verifyLessThanOrEqual(testCase,slow.recommended_s,0.75);
verifyTrue(testCase,isfile(fullfile(opts.runDir,'settle.png')));
% The feedback run takes the measured time.
[backend,~] = mockBench(cfg,bench,struct());
cfg.virtual.iterations = 3;
result = run_lab_feedback(cfg,bench,roiFile,[],struct('backend',backend, ...
    'runDir',fullfile(testCase.TestData.folder,'cal_settle'),'kind','calibration', ...
    'settleFile',fullfile(testCase.TestData.folder,'settle_fast','settle.mat')));
verifyEqual(testCase,result.calibration.metadata.settlingTime,0.05,'AbsTol',1e-12);
verifyTrue(testCase,result.calibration.passed);
end

function testTrajectoryPlans(testCase)
sweep = labTrajectoryPlan('sweep',[1 1.5 2],40);
verifyEqual(testCase,[sweep.g],[1 1.5 2]);
verifyEqual(testCase,[numel(sweep(2).starts) sweep(2).repeats sweep(2).iterations],[1 1 40]);
replicas = labTrajectoryPlan('replicas',2.5,20,30);
verifyEqual(testCase,[numel(replicas.starts) replicas.repeats],[1 30]);
replicas = labTrajectoryPlan('replicas',2.5,10,10,8);
verifyEqual(testCase,cos(replicas.starts),linspace(-0.8,0.8,8),'AbsTol',1e-12);
verifyEqual(testCase,replicas.repeats,10);
seeds = labTrajectoryPlan('seeds',[1 2],40,24);
verifyEqual(testCase,cos(seeds(2).starts),linspace(-0.97,0.97,24),'AbsTol',1e-12);
verifyError(testCase,@() labTrajectoryPlan('dance',1,10),'OpticalChaos:TrajectoryPlan');
end

function testTrajectoriesSweepReplicasAndSeeds(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct());
previewDir = fullfile(testCase.TestData.folder,'preview_traj');
run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
roiFile = fullfile(previewDir,'roi.mat');

% Sweep: three gains, a new scan after every second gain.
[backend,spy] = mockBench(cfg,bench,struct());
runDir = fullfile(testCase.TestData.folder,'traj_sweep');
plan = labTrajectoryPlan('sweep',[1.2 1.6 2.4],12);
result = run_lab_trajectories(cfg,bench,roiFile,plan,struct('backend',backend,'runDir',runDir,'rescanEvery',2));
verifyEqual(testCase,result.completed,[12 12 12]);
verifyEqual(testCase,result.scans,2);
verifyEmpty(testCase,result.stopped);
for name = {'measured_calibration.mat','measured_calibration_after.mat','trajectories_g1p200.mat', ...
        'trajectories_g1p600.mat','trajectories_g2p400.mat','frames.csv','run_summary.mat'}
    verifyTrue(testCase,isfile(fullfile(runDir,name{1})),name{1});
end
saved = load(fullfile(runDir,'trajectories_g2p400.mat'));
data = saved.data;
verifySize(testCase,data.x,[12 1]);
verifyEqual(testCase,data.scanNumbers,2);
verifyEqual(testCase,data.x(1),cos(1.2),'AbsTol',0.06);
verifyEqual(testCase,data.x(2:end),cos(2.4*data.x(1:end-1)),'AbsTol',0.06);
verifyEqual(testCase,mod(2.4*data.x(1:end-1),2*pi),data.q(2:end),'AbsTol',1e-12);
state = spy();
verifyEqual(testCase,[state.cameraCloses state.displayCloses],[1 1]);
verifyTrue(testCase,all(state.gray(:)==0));

% Replicas and seeds at one gain each; a time limit of zero forces a scan before every trajectory.
[backend,~] = mockBench(cfg,bench,struct());
runDir = fullfile(testCase.TestData.folder,'traj_replicas');
plan = labTrajectoryPlan('replicas',2.5,6,2,2);
result = run_lab_trajectories(cfg,bench,roiFile,plan,struct('backend',backend,'runDir',runDir,'rescanAfter_s',0));
saved = load(fullfile(runDir,'trajectories_g2p500.mat')); data = saved.data;
verifySize(testCase,data.x,[6 4]);
verifyEqual(testCase,data.repeatIndex,[1 1 2 2]);
verifyEqual(testCase,data.startIndex,[1 2 1 2]);
verifyEqual(testCase,data.calibrationIndex,1:4);
verifyEqual(testCase,numel(data.calibrations),4);
verifyEqual(testCase,result.scans,5);
verifyEqual(testCase,data.x(1,:),[-0.8 0.8 -0.8 0.8],'AbsTol',0.06);

[backend,~] = mockBench(cfg,bench,struct());
runDir = fullfile(testCase.TestData.folder,'traj_seeds');
plan = labTrajectoryPlan('seeds',1.0,5,4);
run_lab_trajectories(cfg,bench,roiFile,plan,struct('backend',backend,'runDir',runDir));
saved = load(fullfile(runDir,'trajectories_g1p000.mat')); data = saved.data;
verifySize(testCase,data.x,[5 4]);
verifyEqual(testCase,data.x(1,:),linspace(-0.97,0.97,4),'AbsTol',0.06);
verifyEqual(testCase,data.startIndex,1:4);

% A gain listed twice would overwrite its file.
plan = labTrajectoryPlan('sweep',[2 2],5);
verifyError(testCase,@() run_lab_trajectories(cfg,bench,roiFile,plan, ...
    struct('backend',backend,'runDir',fullfile(testCase.TestData.folder,'traj_twice'))),'OpticalChaos:TrajectoryPlan');
end

function testTrajectoriesStopFile(testCase)
cfg = testCase.TestData.cfg; cfg.hardware.enableLive = true;
bench = testCase.TestData.bench;
[backend,~] = mockBench(cfg,bench,struct());
previewDir = fullfile(testCase.TestData.folder,'preview_traj_stop');
run_lab_preview(cfg,bench,struct('backend',backend,'runDir',previewDir,'cropHalf',6));
runDir = fullfile(testCase.TestData.folder,'traj_stop'); mkdir(runDir);
fclose(fopen(fullfile(runDir,'STOP'),'w'));
[backend,spy] = mockBench(cfg,bench,struct());
result = run_lab_trajectories(cfg,bench,fullfile(previewDir,'roi.mat'),labTrajectoryPlan('sweep',[1.2 1.6],8), ...
    struct('backend',backend,'runDir',runDir));
verifyNotEmpty(testCase,result.stopped);
verifyEqual(testCase,result.completed,[0 0]);
verifyTrue(testCase,isfile(fullfile(runDir,'trajectories_g1p200.mat')));
verifyFalse(testCase,isfile(fullfile(runDir,'trajectories_g1p600.mat')));
state = spy();
verifyEqual(testCase,[state.cameraCloses state.displayCloses],[1 1]);
verifyTrue(testCase,all(state.gray(:)==0));
end

function testLab451RefusesBeforeTouchingHardware(testCase)
cfg = setupProject();
name = ['unit_test_' char(java.util.UUID.randomUUID().toString().substring(0,8))];
folder = fullfile(cfg.root,'lab_runs',name); mkdir(folder);
remover = onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
fclose(fopen(fullfile(folder,'roi.mat'),'w'));
verifyError(testCase,@() lab451('preview','300',name),'OpticalChaos:RunExists');
verifyError(testCase,@() lab451('preview','fast','x1'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('preview','300','bad name'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('settle','no_such_preview','x1'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('feedback',name,'no_such_settle','x1','1.4'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('sweep',name,'no_such_settle','x1','1','2.8','61'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('sweep',name,name,'x1','1','2.8','1.5'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('replicas',name,name,'x1','8','10','10'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('seeds',name,name,'x1','0','40','1.0'),'OpticalChaos:Lab451');
verifyError(testCase,@() lab451('dance'),'OpticalChaos:Lab451');
verifyFalse(testCase,isfolder(fullfile(cfg.root,'lab_runs','x1')));
end

function testGuardReportsLockState(testCase)
verifyClass(testCase,labGuard('locked'),'logical');
verifyError(testCase,@() labGuard('other'),'OpticalChaos:LabGuard');
end

% ------------------------------------------------------------------ mock bench
function slm = mockSlmConfig()
slm = struct('name','hamamatsu','slmScreen',2,'slmResH',32,'slmResV',24, ...
    'slmPixelSize',20e-6,'lambda',632e-9,'modMaxGray',196,'invertPhase',false, ...
    'grating',struct('nx',-3,'ny',2));
end

function [backend,spy] = mockBench(cfg,bench,mock)
defaults = struct('delta0',0.6,'visibility',0.8,'peakDN',1500,'noise',1, ...
    'exposureFactor',0.98,'hotRaw',[],'saturateAfter',Inf,'settleTau',0);
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(mock,names{k}), mock.(names{k}) = defaults.(names{k}); end
end
slm = mockSlmConfig();
optics = labOptics(cfg.optics,slm,bench);
[mask2,common] = generateTwoRegionMask(optics);
stream = RandStream('mt19937ar','Seed',451);
[cc,rr] = meshgrid(1:28,1:20);
spot = exp(-((rr-11).^2+(cc-15).^2)/(2*2^2));
state = struct('inits',0,'displays',0,'captures',0,'cameraCloses',0,'displayCloses',0, ...
    'gray',zeros(24,32,'uint8'),'lastRaw',[]);
previousLevel = 0; currentLevel = 0; shownAt = tic;
backend.slmConfig = @() slm;
backend.hardwareConfig = @() struct('camera',struct('exposureTime_us',700,'gain',0));
backend.cameraInit = @init;
backend.cameraCapture = @capture;
backend.cameraClose = @closeCamera;
backend.display = @display;
backend.closeDisplay = @closeDisplay;
spy = @getState;
    function snapshot = getState()
        snapshot = state;
    end
    function cam = init(hw)
        state.inits = state.inits+1;
        cam.device = struct('ExposureTime_us',round(hw.camera.exposureTime_us*mock.exposureFactor), ...
            'Gain',hw.camera.gain);
    end
    function display(phase,slmCfg)
        state.displays = state.displays+1;
        previousLevel = levelNow();
        state.gray = uint8(phase/(2*pi)*slmCfg.modMaxGray); % as optics.display
        shown = double(state.gray)/slm.modMaxGray*2*pi;
        field = exp(1i*(shown-common));
        theta = angle(sum(field(mask2)))-angle(sum(field(~mask2)));
        currentLevel = mock.peakDN*(1+mock.visibility*cos(theta+mock.delta0))/(1+mock.visibility);
        shownAt = tic;
    end
    function level = levelNow()
        % Optional first-order settling of the ROI level after a new pattern.
        weight = 1;
        if mock.settleTau > 0, weight = 1-exp(-toc(shownAt)/mock.settleTau); end
        level = previousLevel+weight*(currentLevel-previousLevel);
    end
    function raw = capture(~)
        state.captures = state.captures+1;
        level = levelNow();
        red = 20+level*spot+mock.noise*randn(stream,size(spot));
        raw = 5*ones(40,56,'uint16');
        raw(2:2:end,2:2:end) = uint16(max(red,0));
        if ~isempty(mock.hotRaw), raw(mock.hotRaw(1),mock.hotRaw(2)) = mock.hotRaw(3); end
        if state.captures > mock.saturateAfter, raw(22,30) = 4000; end
        state.lastRaw = raw;
    end
    function closeCamera(~)
        state.cameraCloses = state.cameraCloses+1;
    end
    function closeDisplay()
        state.displayCloses = state.displayCloses+1;
    end
end
