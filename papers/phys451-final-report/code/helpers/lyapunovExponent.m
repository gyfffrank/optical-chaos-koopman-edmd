function lambda = lyapunovExponent(x, g)
%LYAPUNOVEXPONENT Mean of ln|f'(x_n)| for f(x) = cos(g*x), f'(x) = -g*sin(g*x).
% x holds the states of one trajectory after the transient.
lambda = mean(log(abs(g*sin(g*x(:)))));
end
