function model = fitEDMD(X, Y, type, degree, ridge)
%FITEDMD Extended dynamic mode decomposition: the matrix K with Psi(Y) ~ Psi(X)*K.
% X and Y are matched snapshots, Y = f(X). K minimises
%     ||Psi(X)*K - Psi(Y)||_F^2 / M + ridge*||K||_F^2
% and is computed from the SVD of Psi(X), not from the normal equations.
% The state is read back from the lifted vector with model.decoder (the column that is x).
P = buildDictionary(X,type,degree);
Q = buildDictionary(Y,type,degree);
[U,S,V] = svd(P,'econ');
s = diag(S);
keep = s > max(size(P))*eps(max(s));          % singular directions that carry data
weights = zeros(size(s));
weights(keep) = s(keep)./(s(keep).^2 + numel(X)*ridge);
K = V*(weights.*(U'*Q));
decoder = zeros(size(P,2),1);
if strcmp(type,'linear')
    decoder(1) = 1;
else
    K(:,1) = 0; K(1,1) = 1;                   % the constant observable stays constant
    decoder(2) = 1;
end
eigenvalues = eig(K);
[~,order] = sort(abs(eigenvalues),'descend');
model = struct('K',K,'decoder',decoder,'type',type,'degree',degree, ...
    'eigenvalues',eigenvalues(order),'rank',nnz(keep),'conditionNumber',s(1)/s(end));
end
