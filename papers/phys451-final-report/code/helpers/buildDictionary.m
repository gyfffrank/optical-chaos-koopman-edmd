function Psi = buildDictionary(x, type, degree)
%BUILDDICTIONARY Observables of the scalar state x: one sample per row, one observable per column.
% 'chebyshev'   T_0(x) ... T_degree(x), by the recurrence T_(k+1) = 2x T_k - T_(k-1)
% 'polynomial'  1, x, ..., x^degree
% 'linear'      x alone (ordinary DMD)
x = x(:);
switch type
    case 'chebyshev'
        Psi = ones(numel(x),degree+1);
        Psi(:,2) = x;
        for k = 2:degree
            Psi(:,k+1) = 2*x.*Psi(:,k)-Psi(:,k-1);
        end
    case 'polynomial'
        Psi = ones(numel(x),degree+1);
        for k = 1:degree
            Psi(:,k+1) = x.*Psi(:,k);
        end
    case 'linear'
        Psi = x;
end
end
