function fit = fitFringe(theta, signal)
%FITFRINGE Linear least-squares fit of S = A + B*cos(theta + delta).
% Written as S = A + C*cos(theta) + D*sin(theta), the model is linear in (A,C,D);
% then B = hypot(C,D) and delta = atan2(-D,C).
theta = theta(:); signal = signal(:);
design = [ones(size(theta)) cos(theta) sin(theta)];
coefficients = design\signal;
fit.A = coefficients(1);
fit.B = hypot(coefficients(2),coefficients(3));
fit.delta = atan2(-coefficients(3),coefficients(2));
fit.fitted = design*coefficients;
fit.rmse = sqrt(mean((signal-fit.fitted).^2));
fit.visibility = fit.B/fit.A;
fit.conditionNumber = cond(design);
end
