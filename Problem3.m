%% Problem 3(a)
lambda_values = [4 2 1 0.5];

lambda = 0.5;

figure;
hold on;

n = 128;

h = 1/n;

% Midpoint nodes
t = ((1:n) - 1/2)*h;

% K function definition
K = @(s,t) cos(pi*s*t);

% Coefficient matrix and RHS vector
A = lambda*eye(n);
b = ones(n,1);

% Construct coefficient matrix
for i = 1:n
    for j = 1:n
        A(i,j) = A(i,j) - h*K(t(i),t(j));
    end
end

% Solve linear system
x = GaussianElimination(A,b);

% Plot approximate solution
plot(t, x, '.-','MarkerSize', 2, 'LineWidth', 2);
xlabel('t');
ylabel('Approximate solution');
title(sprintf('Approximate Solution for \\lambda = %g, n = %d', lambda, n));
grid on;

exportgraphics(gcf, ...
    'prog4_3a4.png', ...
    'ContentType','auto');