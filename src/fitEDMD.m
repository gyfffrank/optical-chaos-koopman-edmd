function model = fitEDMD(X, Y, options)
%FITEDMD Estimate PsiY ~= PsiX*K with an SVD, without normal equations.
% X,Y are matched scalar snapshots, one sample per row (vectors accepted).
% options: dictionary, degree, ridge (lambda), svdTolerance (absolute).
% Objective: ||PsiX*K-PsiY||_F^2/M + lambda*||K||_F^2. The constant
% observable is constrained to propagate exactly when present. State
% reconstruction uses the dictionary's exact x column when available.
% Eigenfunctions are Psi(x)*model.eigenvectors (right eigenvectors of K).
% Rank deficiency is expected for data confined to a finite periodic orbit.
if nargin < 3, options = struct(); end
dictionary = option(options,'dictionary','chebyshev');
degree = option(options,'degree',12);
ridge = option(options,'ridge',0);
validateattributes(ridge,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(X,{'numeric'},{'real','finite','vector','nonempty'});
validateattributes(Y,{'numeric'},{'real','finite','vector','nonempty'});
X = double(X(:)); Y = double(Y(:));
if numel(X) ~= numel(Y)
    error('EDMD:SnapshotMismatch','X and Y must have the same sample count.');
end
P = buildDictionary(X,dictionary,degree);
Q = buildDictionary(Y,dictionary,degree);
[U,S,V] = svd(P,'econ');
s = diag(S); % Rectangular S for fewer samples than observables is supported.
r = numel(s); U = U(:,1:r); V = V(:,1:r);
tolerance = option(options,'svdTolerance',max(size(P))*eps(max(s)));
validateattributes(tolerance,{'numeric'},{'scalar','finite','nonnegative'});
keep = s > tolerance;
weights = zeros(size(s));
if ridge == 0
    weights(keep) = 1./s(keep);
else
    weights(keep) = s(keep)./(s(keep).^2 + numel(X)*ridge);
end
K = V*(weights.*(U'*Q));
hasConstant = ~strcmpi(dictionary,'linear');
if hasConstant
    K(:,1) = 0; K(1,1) = 1;
end
decoder = zeros(size(P,2),1);
if strcmpi(dictionary,'linear')
    decoder(1) = 1;
elseif any(strcmpi(dictionary,{'polynomial','monomial','chebyshev'})) && degree >= 1
    decoder(2) = 1;
else
    % Phase dictionaries do not contain the unwrapped phase q itself.
    % This decoder is only a least-squares reconstruction on the training set.
    reciprocal = zeros(size(s)); reciprocal(keep) = 1./s(keep);
    decoder = V*(reciprocal.*(U'*X));
end
[vectors,values] = eig(K);
[~,order] = sort(abs(diag(values)),'descend');
model = struct('K',K,'decoder',decoder,'dictionary',char(dictionary), ...
    'degree',degree,'ridge',ridge,'eigenvalues',diag(values), ...
    'eigenvectors',vectors,'singularValues',s,'rank',nnz(keep), ...
    'nObservables',size(P,2),'nSamples',numel(X), ...
    'svdTolerance',tolerance,'conditionNumber',Inf, ...
    'effectiveConditionNumber',Inf);
model.eigenvalues = model.eigenvalues(order);
model.eigenvectors = model.eigenvectors(:,order);
if any(keep), model.effectiveConditionNumber = s(1)/s(find(keep,1,'last')); end
if nnz(keep) == size(P,2), model.conditionNumber = s(1)/s(end); end
model.relativeLiftResidual = norm(P*K-Q,'fro')/max(norm(Q,'fro'),eps);
model.stateTrainingRMSE = sqrt(mean((P*K*decoder-Y).^2));
model.convention = 'Samples are rows: PsiY = PsiX*K; eigenfunctions Psi*v.';
end

function value = option(options,name,fallback)
if isfield(options,name), value = options.(name); else, value = fallback; end
end
