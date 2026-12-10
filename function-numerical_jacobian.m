function [A, B] = numerical_jacobian(f, x0, u0)
%NUMERICAL_JACOBIAN  Central-difference Jacobians of dx = f(x,u) at (x0,u0).
n = numel(x0);  m = numel(u0);  h = 1e-6;
A = zeros(n);  B = zeros(n, m);
for i = 1:n
    e = zeros(n,1);  e(i) = h;
    A(:,i) = (f(x0 + e, u0) - f(x0 - e, u0)) / (2*h);
end
for j = 1:m
    e = zeros(m,1);  e(j) = h;
    B(:,j) = (f(x0, u0 + e) - f(x0, u0 - e)) / (2*h);
end
end
