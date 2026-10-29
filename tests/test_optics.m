function tests = test_optics
tests=functiontests(localfunctions);
end

function testPowerConservationEvenAndOdd(testCase)
for dimensions={[48 64],[47 65]}
    optics=defaultOpticsConfig(); optics.gridSize=dimensions{1};
    model=prepareFourierModel(optics);
    [xx,yy]=meshgrid(1:optics.gridSize(2),1:optics.gridSize(1));
    phase=0.3*sin(xx/7)+0.7*cos(yy/9)+1.3*model.mask2;
    [frame,info]=simulateFourierCamera(phase,optics,model);
    verifyEqual(testCase,sum(frame(:)),sum(model.amplitude(:).^2),'RelTol',5e-14);
    verifyLessThan(testCase,info.powerRelativeError,5e-14);
end
end

function testCoordinatesAndGratingPeak(testCase)
for dimensions={[48 64],[47 65]}
    optics=defaultOpticsConfig(); optics.gridSize=dimensions{1};
    optics.gratingCycles=[2 -3];
    model=prepareFourierModel(optics);
    [frame,info]=simulateFourierCamera(model.commonPhase,optics,model);
    [~,idx]=max(frame(:)); [row,col]=ind2sub(optics.gridSize,idx);
    expected=floor(optics.gridSize/2)+1+optics.gratingCycles;
    verifyEqual(testCase,[row col],expected);
    verifyEqual(testCase,info.xFocal(floor(optics.gridSize(2)/2)+1),0,'AbsTol',eps);
    verifyEqual(testCase,diff(info.xFocal(1:2)), ...
        optics.wavelength*optics.focalLength/(optics.gridSize(2)*optics.pixelPitch(2)), ...
        'RelTol',1e-13);
    verifyEqual(testCase,diff(info.yFocal(1:2)), ...
        optics.wavelength*optics.focalLength/(optics.gridSize(1)*optics.pixelPitch(1)), ...
        'RelTol',1e-13);
end
end

function testFiniteROISinusoidAndConstantTotalPower(testCase)
optics=defaultOpticsConfig(); optics.gridSize=[48 64];
model=prepareFourierModel(optics); theta=linspace(0,2*pi,31).';
signal=zeros(size(theta)); powers=signal;
for k=1:numel(theta)
    [frame,info]=simulateFourierCamera(model.commonPhase+theta(k)*model.mask2,optics,model);
    signal(k)=info.signal; powers(k)=sum(frame(:));
end
fit=calibrateInterference(theta,signal);
verifyTrue(testCase,fit.passed);
verifyLessThan(testCase,fit.relativeResidual,1e-12);
verifyGreaterThan(testCase,max(signal)-min(signal),1e-3);
verifyLessThan(testCase,(max(powers)-min(powers))/mean(powers),1e-13);
end

function testFitRecoveryAndPhaseCompensation(testCase)
theta=linspace(0,2*pi,41).'; A=7; B=2; delta=0.73;
signal=A+B*cos(theta+delta);
fit=calibrateInterference(theta,signal);
verifyEqual(testCase,[fit.A fit.B fit.delta],[A B delta],'AbsTol',1e-13);
q=linspace(-7,8,100).'; corrected=mod(q-fit.delta,2*pi);
normalized=(A+B*cos(corrected+delta)-fit.A)/fit.B;
verifyEqual(testCase,normalized,cos(q),'AbsTol',1e-13);
end

function testOpticalPhaseCompensationWithWavefront(testCase)
optics=defaultOpticsConfig(); optics.gridSize=[48 64];
[mask2,~,~,~]=generateTwoRegionMask(optics);
optics.staticWavefront=0.83*mask2;
model=prepareFourierModel(optics); theta=linspace(0,2*pi,25).';
signal=zeros(size(theta));
for k=1:numel(theta)
    [~,info]=simulateFourierCamera(model.commonPhase+theta(k)*model.mask2,optics,model);
    signal(k)=info.signal;
end
fit=calibrateInterference(theta,signal);
for q=[0 0.3 2.1 5.7]
    commanded=mod(q-fit.delta,2*pi);
    [~,info]=simulateFourierCamera(model.commonPhase+commanded*model.mask2,optics,model);
    verifyEqual(testCase,(info.signal-fit.A)/fit.B,cos(q),'AbsTol',1e-12);
end
end

function testContrastAndSaturationFailures(testCase)
theta=linspace(0,2*pi,17).';
fit=calibrateInterference(theta,ones(size(theta)));
verifyFalse(testCase,fit.passed);
signal=3+cos(theta);
fit=calibrateInterference(theta,signal,struct('saturationLevel',3.9));
verifyFalse(testCase,fit.passed); verifyTrue(testCase,fit.saturated);
fit=calibrateInterference(theta,signal,struct('saturationDetected',true));
verifyFalse(testCase,fit.passed);
end

function testFullPlaneROIRejected(testCase)
optics=defaultOpticsConfig(); optics.roiMask=true(optics.gridSize);
verifyError(testCase,@()prepareFourierModel(optics),'opticalChaos:InvalidROI');
end

function testReducedCoherenceAndBackground(testCase)
optics=defaultOpticsConfig(); optics.gridSize=[48 64];
model=prepareFourierModel(optics);
[~,baseline]=simulateFourierCamera(model.commonPhase,optics,model);
optics.visibility=0.3; optics.background=2;
[frame,info]=simulateFourierCamera(model.commonPhase,optics,model);
verifyEqual(testCase,sum(frame(:)),model.totalInputPower+2*numel(frame),'RelTol',1e-13);
verifyEqual(testCase,info.totalCoherentPower,baseline.totalCoherentPower,'RelTol',1e-13);
end
