function tests = test_scalar
%TEST_SCALAR Numerical invariants for the ideal feedback map.
tests = functiontests(localfunctions);
end

function testOneStep(testCase)
x = [-1 -0.2 0 0.4 1]; g = 1.7; b = 0.3;
verifyEqual(testCase,iterateCosineMap(x,g,b),cos(b+g*x),'AbsTol',1e-15);
verifyEqual(testCase,iterateCosineMap([0.2;0.3],[1 2],0), ...
    cos([0.2;0.3].*[1 2]),'AbsTol',1e-15);
end

function testSavedStateConvention(testCase)
x = simulateCosineMap(0.2,1.4,0.1,0,4);
verifySize(testCase,x,[4 1]);
verifyEqual(testCase,x(1),0.2);
verifyEqual(testCase,x(2:end),cos(0.1+1.4*x(1:end-1)),'AbsTol',1e-15);
y = simulateCosineMap(0.2,1.4,0.1,3,1);
verifyEqual(testCase,y,x(4),'AbsTol',1e-15);
end

function testAnalyticalDerivative(testCase)
x = linspace(-0.9,0.9,37); h = 1e-6; g = 2.2; b = 0.17;
finiteDifference = (iterateCosineMap(x+h,g,b)-iterateCosineMap(x-h,g,b))/(2*h);
verifyEqual(testCase,cosineMapDerivative(x,g,b),finiteDifference,'AbsTol',4e-10);
end

function testFlipThreshold(testCase)
r = findBifurcation();
verifyEqual(testCase,r.g,1.3191565,'AbsTol',1e-7);
verifyEqual(testCase,r.multiplier,-1,'AbsTol',2e-12);
verifyLessThan(testCase,abs(r.fixedPointResidual),1e-12);
verifyTrue(testCase,r.referenceVerified);
end

function testContractionConvergence(testCase)
for g = [0 0.5 0.95]
    fixed = zeros(1,3);
    for j=1:3
        initial = [-0.9 0.1 0.8];
        x = simulateCosineMap(initial(j),g,0,500,64);
        fixed(j) = x(end);
        verifyLessThan(testCase,max(abs(diff(x))),1e-12);
    end
    verifyLessThan(testCase,max(fixed)-min(fixed),1e-12);
end
end

function testPositiveChaoticLyapunov(testCase)
x = simulateCosineMap(0.123,2,0,3000,12000);
lambda = estimateLyapunov(x,2,0);
verifyGreaterThan(testCase,lambda,0.05);
verifyLessThan(testCase,lambda,log(2)+1e-12);
end

function testPeriodDetection(testCase)
for pair = [0.5 1.4 1.9;1 2 4]
    x = simulateCosineMap(0.123,pair(1),0,3000,1024);
    diagnostic = diagnoseOrbit(x,pair(1),0);
    verifyEqual(testCase,diagnostic.period,pair(2));
    verifyLessThan(testCase,abs(diagnostic.orbitMultiplier),1);
end
end

function testZeroDerivative(testCase)
[lambda,details] = estimateLyapunov(ones(20,1),0,0);
verifyEqual(testCase,lambda,-Inf);
verifyEqual(testCase,details.zeroDerivativeCount,20);
end

function testReproducibleScalar(testCase)
a = simulateCosineMap(0.123,2,0,200,1000);
b = simulateCosineMap(0.123,2,0,200,1000);
verifyEqual(testCase,a,b);
end
