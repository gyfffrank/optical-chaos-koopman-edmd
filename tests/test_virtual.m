function tests = test_virtual
%TEST_VIRTUAL Test the lab sequence through isolated simulated interfaces.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fileparts(fileparts(mfilename('fullpath'))));
cfg = setupProject();
optics = cfg.optics;
optics.gridSize = [24 32];
optics.beamWaist = 0.12e-3;
optics.roiHalfWidth = [0 0];
[mask2,~] = generateTwoRegionMask(optics);
optics.staticWavefront = 0.47*double(mask2);
options = cfg.virtual;
options.iterations = 40;
options.g = 1.4;
options.b = 0.13;
options.q0 = acos(0.23);
options.rawFrameStride = 7;
scan = cfg.calibration;
scan.phaseCount = 17;
scan.framesPerPhase = 2;
io = makeVirtualExperiment(optics,options);
calibration = runCalibration(io,optics,options,scan);
assert(calibration.passed,'Baseline virtual calibration failed.');
testCase.TestData.optics = optics;
testCase.TestData.options = options;
testCase.TestData.scan = scan;
testCase.TestData.calibration = calibration;
end

function testIdealMapAndPhaseCompensation(testCase)
o = testCase.TestData.options;
optics = testCase.TestData.optics;
cal = testCase.TestData.calibration;
verifyEqual(testCase,cal.delta,0.47,'AbsTol',2e-12);
io = makeVirtualExperiment(optics,o);
result = runFeedbackLoop(io,optics,cal,o);
verifyEqual(testCase,result.x,cos(result.q),'AbsTol',2e-12);
verifyEqual(testCase,result.x(1),cos(o.q0),'AbsTol',2e-12);
verifyEqual(testCase,result.x(2:end), ...
    cos(o.b+o.g*result.x(1:end-1)),'AbsTol',2e-12);
verifyEqual(testCase,result.latentX,result.x,'AbsTol',1e-14);
verifyEqual(testCase,result.completedIterations,o.iterations);
verifyEqual(testCase,numel(result.rawFrames),ceil(o.iterations/o.rawFrameStride));
verifyTrue(testCase,all(diff(result.frameId)>0));
verifyEqual(testCase,result.theta,mod(result.q-cal.delta,2*pi),'AbsTol',1e-14);
end

function testNoiseReproducibleWithSeed(testCase)
o = testCase.TestData.options;
optics = testCase.TestData.optics;
cal = testCase.TestData.calibration;
o.readNoiseStd = 0.01*cal.B;
first = runFeedbackLoop(makeVirtualExperiment(optics,o),optics,cal,o);
second = runFeedbackLoop(makeVirtualExperiment(optics,o),optics,cal,o);
verifyEqual(testCase,first.signal,second.signal);
verifyEqual(testCase,first.x,second.x);
verifyEqual(testCase,first.rawFrames,second.rawFrames);
verifyGreaterThan(testCase,std(first.x-first.latentX),0);
o.seed = o.seed+1;
third = runFeedbackLoop(makeVirtualExperiment(optics,o),optics,cal,o);
verifyNotEqual(testCase,first.signal,third.signal);
end

function testRejectFailedCalibration(testCase)
o = testCase.TestData.options; optics = testCase.TestData.optics;
cal = testCase.TestData.calibration;
[io,stats] = mockInterface(optics.gridSize,'fresh');
cal.passed = false;
verifyError(testCase,@() runFeedbackLoop(io,optics,cal,o),'OpticalChaos:InvalidCalibration');
verifyEqual(testCase,countValue(stats,'displays'),0);
cal.passed = true; cal.B = 0;
verifyError(testCase,@() runFeedbackLoop(io,optics,cal,o),'OpticalChaos:InvalidCalibration');
end

function testLiveLoopDisabled(testCase)
o = testCase.TestData.options; optics = testCase.TestData.optics;
[io,stats] = mockInterface(optics.gridSize,'fresh'); io.isLive = true;
verifyError(testCase,@() runFeedbackLoop(io,optics,testCase.TestData.calibration,o), ...
    'OpticalChaos:LiveDisabled');
verifyEqual(testCase,countValue(stats,'displays'),0);
verifyError(testCase,@() runCalibration(io,optics,o,testCase.TestData.scan), ...
    'OpticalChaos:LiveDisabled');
verifyEqual(testCase,countValue(stats,'displays'),0);
verifyEqual(testCase,countValue(stats,'resets'),0);
end

function testSaturationStopsAndResets(testCase)
o = testCase.TestData.options; optics = testCase.TestData.optics;
[io,stats] = mockInterface(optics.gridSize,'saturated');
verifyError(testCase,@() runFeedbackLoop(io,optics,testCase.TestData.calibration,o), ...
    'OpticalChaos:Saturation');
state = stats();
verifyEqual(testCase,state.resets,1);
verifyEqual(testCase,state.captures,1);
verifyEqual(testCase,state.displays,1);
end

function testVirtualSaturatedCalibrationFails(testCase)
o = testCase.TestData.options; optics = testCase.TestData.optics;
o.saturationLevel = 0;
io = makeVirtualExperiment(optics,o);
cal = runCalibration(io,optics,o,testCase.TestData.scan);
verifyFalse(testCase,cal.passed);
verifyTrue(testCase,cal.saturated);
verifyError(testCase,@() runFeedbackLoop(io,optics,cal,o),'OpticalChaos:InvalidCalibration');
end

function testFrameFreshnessRetries(testCase)
o = testCase.TestData.options;
[io,stats] = mockInterface([3 4],'freshAfterTwo');
[frame,info,discarded] = acquireFreshFrame(io,0,o);
verifySize(testCase,frame,[3 4]);
verifyEqual(testCase,discarded,2);
verifyEqual(testCase,info.frameId,3);
verifyEqual(testCase,countValue(stats,'captures'),3);
end

function testStaleLimitAndCleanup(testCase)
o = testCase.TestData.options; optics = testCase.TestData.optics;
[io,stats] = mockInterface(optics.gridSize,'stale');
verifyError(testCase,@() runFeedbackLoop(io,optics,testCase.TestData.calibration,o), ...
    'OpticalChaos:StaleFrame');
verifyEqual(testCase,countValue(stats,'captures'),8);
verifyEqual(testCase,countValue(stats,'resets'),1);
end

function testConfiguredBufferDiscard(testCase)
o = testCase.TestData.options; o.discardFrames = 3;
[io,stats] = mockInterface([3 4],'fresh');
[~,info,discarded] = acquireFreshFrame(io,0,o);
verifyEqual(testCase,countValue(stats,'captures'),4);
verifyEqual(testCase,info.frameId,4);
verifyEqual(testCase,discarded,3);
end

function testUserStopResets(testCase)
o = testCase.TestData.options; optics = testCase.TestData.optics;
o.stopRequested = @() true;
[io,stats] = mockInterface(optics.gridSize,'fresh');
result = runFeedbackLoop(io,optics,testCase.TestData.calibration,o);
verifyEqual(testCase,result.completedIterations,0);
verifyEmpty(testCase,result.x);
verifyEqual(testCase,countValue(stats,'displays'),0);
verifyEqual(testCase,countValue(stats,'resets'),1);
end

function testPhaseQuantizationAndSettling(testCase)
o = testCase.TestData.options;
o.phaseLevels = 256;
slm = virtualSLM(zeros(2),o);
slm.displayPhasePattern(ones(2)*1.234);
level = slm.getPhase()*256/(2*pi);
verifyEqual(testCase,level,round(level),'AbsTol',2e-13);
o.phaseLevels = 0; o.settlingFraction = 0.5;
slm = virtualSLM(zeros(2),o);
slm.displayPhasePattern(ones(2));
verifyEqual(testCase,slm.getPhase(),ones(2)*0.5,'AbsTol',1e-14);
slm.displayPhasePattern(ones(2));
verifyEqual(testCase,slm.getPhase(),ones(2)*0.75,'AbsTol',1e-14);
slm.resetToPhase(0.2);
verifyEqual(testCase,slm.getPhase(),ones(2)*0.2,'AbsTol',1e-14);
end

function value = countValue(stats,name)
state = stats(); value = state.(name);
end

function [io,stats] = mockInterface(gridSize,mode)
% No physical I/O; counters prove ordering and onCleanup behavior.
state = struct('displays',0,'captures',0,'resets',0);
io = struct('isLive',false,'displayPhasePattern',@displayPattern, ...
    'captureCameraFrame',@capture,'reset',@reset);
stats = @getStats;
    function snapshot = getStats()
        snapshot = state;
    end
    function displayPattern(~)
        state.displays = state.displays+1;
    end
    function [frame,info] = capture()
        state.captures = state.captures+1;
        frame = ones(gridSize);
        stale = strcmp(mode,'stale') || ...
            (strcmp(mode,'freshAfterTwo') && state.captures<=2);
        info = struct('frameId',state.captures,'timestamp',double(state.captures), ...
            'stale',stale,'saturated',strcmp(mode,'saturated'));
    end
    function reset()
        state.resets = state.resets+1;
    end
end
