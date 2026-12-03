%% Problem 4
n = 80;

% Coefficient matrix
A = diag(2*(1:n)) ...
    + diag(0.5*(1:n-2), 2) ...
    + diag(0.5*(3:n), -2) ...
    + diag(0.25*(1:n-4), 4) ...
    + diag(0.25*(5:n), -4);

% Construct right-hand-side vector
b = pi*ones(n,1);

x0 = ones(n,1);
TOL = 10^(-5);
N = 1000;

% Measure run times
t_g = timeit(@() GaussianElimination(A,b));
t_j = timeit(@() JacobiMethod(A,b,x0,TOL,N));
t_gs = timeit(@() GaussSeidel(A,b,x0,TOL,N));

fprintf('Gaussian Elimination:          %.6e seconds\n',t_g);
fprintf('Jacobi Method:                 %.6e seconds\n',t_j);
fprintf('Gauss-Seidel Method:           %.6e seconds\n',t_gs);

% Validate errors 
exact = GaussianElimination(A,b);
x_j = JacobiMethod(A,b,x0,TOL,N);
x_gs = GaussSeidel(A,b,x0,TOL,N);

err_j = norm(exact - x_j, inf);
err_gs = norm(exact - x_gs, inf);

fprintf('\nJacobi Error:                 %.6e\n',err_j);
fprintf('Gauss-Seidel Error:           %.6e\n',err_gs);

% Compute spectral radius 
% Decompose A = D - L - U
D = diag(diag(A));
L = -tril(A,-1);
U = -triu(A,1);

% Construct iteration matrices
T_j = D\(L+U);
T_gs = (D-L)\U;

% Compute spectral radii
rho_j = max(abs(eig(T_j)));
rho_gs = max(abs(eig(T_gs)));

fprintf('\nJacobi spectral radius:        %.6f\n',rho_j);
fprintf('Gauss-Seidel spectral radius:  %.6f\n',rho_gs);