function tests = test_edmd
tests = functiontests(localfunctions);
end

function testDictionaryValues(testCase)
x = [-1;0;0.5;1];
P = buildDictionary(x,'polynomial',3);
T = buildDictionary(x,'chebyshev',3);
verifyEqual(testCase,P,[ones(4,1),x,x.^2,x.^3],'AbsTol',1e-14);
verifyEqual(testCase,T,[ones(4,1),x,2*x.^2-1,4*x.^3-3*x],'AbsTol',1e-14);
Q = buildDictionary(x,'trigonometric',2);
verifyEqual(testCase,Q,[ones(4,1),cos(x),sin(x),cos(2*x),sin(2*x)],'AbsTol',1e-14);
end

function testDimensionsAndConvention(testCase)
X = linspace(-1,1,100).'; Y = 0.6*X;
m = fitEDMD(X,Y,struct('dictionary','chebyshev','degree',4));
verifySize(testCase,m.K,[5 5]); verifySize(testCase,m.decoder,[5 1]);
verifySize(testCase,m.eigenvalues,[5 1]); verifySize(testCase,m.eigenvectors,[5 5]);
verifyEqual(testCase,buildDictionary(X,'chebyshev',4)*m.K,buildDictionary(Y,'chebyshev',4),'AbsTol',1e-12);
verifyEqual(testCase,m.rank,5);
verifyLessThan(testCase,m.conditionNumber,10);
values = evaluateEigenfunctions(m,X);
verifyEqual(testCase,buildDictionary(X,'chebyshev',4)*m.K*m.eigenvectors,values.*m.eigenvalues.','AbsTol',1e-12);
end

function testLinearBenchmark(testCase)
X = linspace(-1,1,101).'; Y = 0.82*X;
m = fitEDMD(X,Y,struct('dictionary','linear','degree',1));
p = predictEDMD(m,[-0.7 0.33],25);
expected = (0.82.^(0:25).')*[-0.7 0.33];
verifyEqual(testCase,p,expected,'AbsTol',1e-12);
end

function testAffineBenchmarkAndConstant(testCase)
X = linspace(-1,1,51).'; Y = 0.72*X+0.11;
m = fitEDMD(X,Y,struct('degree',1,'ridge',0));
p = predictEDMD(m,0.2,30);
expected = zeros(31,1); expected(1) = 0.2;
for j = 1:30, expected(j+1) = 0.72*expected(j)+0.11; end
verifyEqual(testCase,p,expected,'AbsTol',1e-12);
m = fitEDMD(X,Y,struct('degree',6,'ridge',1e-2));
verifyEqual(testCase,m.K(:,1),[1;zeros(6,1)],'AbsTol',0);
end

function testLiftPropagationDoesNotRelift(testCase)
X = linspace(-1,1,100).'; Y = cos(2*X);
m = fitEDMD(X,Y,struct('degree',2,'ridge',1e-8));
[p,lift] = predictEDMD(m,0.27,4);
P = buildDictionary(0.27,m.dictionary,m.degree);
verifyEqual(testCase,p(5),P*m.K^4*m.decoder,'AbsTol',1e-12);
verifyEqual(testCase,reshape(lift(5,1,:),1,[]),P*m.K^4,'AbsTol',1e-12);
relifted = buildDictionary(p(2),m.dictionary,m.degree)*m.K*m.decoder;
verifyGreaterThan(testCase,abs(p(3)-relifted),1e-5);
end

function testRankDeficiencyAndUnderdeterminedFit(testCase)
m = fitEDMD(ones(20,1)*0.5,ones(20,1)*0.5,struct('degree',8));
verifyEqual(testCase,m.rank,1); verifyEqual(testCase,m.conditionNumber,Inf);
verifyTrue(testCase,all(isfinite(m.K(:))));
m = fitEDMD([-0.5;0.2],[0.3;0.4],struct('degree',10));
verifySize(testCase,m.K,[11 11]); verifyLessThanOrEqual(testCase,m.rank,2);
verifyTrue(testCase,all(isfinite(m.K(:))));
end

function testRidgeObjectiveScaling(testCase)
X = linspace(-1,1,51).'; Y = 0.6*X;
o = struct('dictionary','linear','degree',1,'ridge',0.02);
m1 = fitEDMD(X,Y,o); m2 = fitEDMD([X;X],[Y;Y],o);
verifyEqual(testCase,m1.K,m2.K,'AbsTol',1e-12);
verifyEqual(testCase,m1.K,(X'*Y)/(X'*X+numel(X)*o.ridge),'AbsTol',1e-12);
end

function testPeriodicRootsOfUnity(testCase)
% A closed four-state orbit is exactly represented by four independent
% polynomial observables. Its sampled Koopman operator is a cyclic shift.
orbit = [-0.8;0.1;0.9;-0.3];
X = repmat(orbit,25,1); Y = repmat(orbit([2 3 4 1]),25,1);
m = fitEDMD(X,Y,struct('dictionary','chebyshev','degree',3,'ridge',0));
roots = exp(2i*pi*(0:3)'/4);
verifyLessThan(testCase,max(min(abs(roots-m.eigenvalues.'),[],2)),1e-12);
prediction = predictEDMD(m,orbit(1),12);
expected = repmat(orbit,4,1);
verifyEqual(testCase,prediction,expected(1:13),'AbsTol',1e-11);
end

function testIndependentNonlinearValidation(testCase)
X = linspace(-1,1,200).'; Y = cos(2*X);
validation = [-0.773;0.213;0.841];
verifyFalse(testCase,any(ismember(validation,X)));
m = fitEDMD(X,Y,struct('dictionary','chebyshev','degree',12,'ridge',0));
prediction = predictEDMD(m,validation,1);
verifyEqual(testCase,prediction(2,:).',cos(2*validation),'AbsTol',1e-8);
end

function testInvalidInput(testCase)
verifyError(testCase,@()fitEDMD([1;2],[1;2;3]),'EDMD:SnapshotMismatch');
verifyError(testCase,@()buildDictionary(1,'unknown',2),'EDMD:UnknownDictionary');
end
