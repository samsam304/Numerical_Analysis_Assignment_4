function z = FredholmSolver(t,w,lambda)

n = length(t);
K = @(s,t) cos(pi*s*t);

A = lambda*eye(n);
b = ones(n,1);

% Construct coefficient matrix
for i = 1:n
    for j = 1:n
        A(i,j) = A(i,j) - w(j)*K(t(i),t(j));
    end
end

z = GaussianElimination(A,b);