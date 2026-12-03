%% Problem 3(a)
lambda_values = [4 2 1 0.5];

lambda = 0.5;

n_vals = [2, 4, 8, 16, 32, 64, 128];

figure;
hold on;

for i = 1:length(n_vals)

n = n_vals(i);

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
title(sprintf('Approximate Solution for \\lambda = %g', lambda));
grid on;

end

exportgraphics(gcf, ...
    'prog4_3a4.png', ...
    'ContentType','auto');


% %% Problem 3(b) Part 1
% % Prerequisite: Determine appropriate reference solution
% format longG
% 
% n_values = [2 4 8 16 32 64 128];
% 
% lambda = 4;
% 
% s = linspace(0,1,1001)';
% 
% % Reconstruct solution
% X = @(s,t,w,z,lambda) (1 + cos(pi*s*t')*(w.*z))/lambda;
% 
% solutions = zeros(length(s),length(n_values));
% 
% % Compute solutions for increasing n
% for i = 1:length(n_values)
% 
%     n = n_values(i);
% 
%     [t,w] = lgwt(n,0,1);
% 
%     z = FredholmSolver(t,w,lambda);
% 
%     solutions(:,i) = X(s,t,w,z,lambda);
% 
% end
% 
% % Compute differences between successive approximations
% E = zeros(length(n_values)-1,1);
% 
% for i = 1:length(E)
% 
%     E(i) = norm(solutions(:,i+1)-solutions(:,i),inf);
% 
% end
% 
% Results = table(n_values(2:end)',E, ...
%     'VariableNames',{'Numer of Nodes',...
%     'Succesive Approximation Difference'});
% 
% fprintf('\nSuccessive Errors:\n')
% disp(Results);


% %% Problem 3(b) Part 2
% % Adequate reference solution has 32 nodes
% format default
% 
% a = 0;
% b = 1;
% 
% lambda_values = [4 2 1 0.5];
% 
% s = linspace(0,1,1001)';
% 
% % Reconstruct solution
% X = @(s,t,w,z,lambda) (1 + cos(pi*s*t')*(w.*z))/lambda;
% 
% % Composite Midpoint rule
% n_M = 32;
% h = (b-a)/n_M;
% 
% t_M = a + ((1:n_M)' - 1/2)*h;
% w_M = h*ones(n_M, 1);
% 
% % Reference solution quadrature
% [t_ref, w_ref] = lgwt(32, a, b);
% 
% % Max number of nodes
% N = 10;
% 
% % Storing results
% n_required = zeros(length(lambda_values), 1);
% E_M = zeros(length(lambda_values), 1);
% E_G = zeros(length(lambda_values), 1);
% 
% for i = 1:length(lambda_values)
% 
%     lambda = lambda_values(i);
% 
%     % Compute reference solution
%     z_ref = FredholmSolver(t_ref, w_ref, lambda);
%     x_ref = X(s, t_ref, w_ref, z_ref, lambda);
% 
%     % Compute midpoint solution
%     z_M = FredholmSolver(t_M, w_M, lambda);
%     x_M = X(s, t_M, w_M, z_M, lambda);
% 
%     % Compute midpoint error
%     E_M(i) = norm(x_M-x_ref, inf);
% 
%     errors = zeros(N, 1);
% 
%     for n = 1:N
% 
%         % Generate Gaussian quadrature
%         [t_G, w_G] = lgwt(n, a, b);
% 
%         % Solve linear system
%         z_G = FredholmSolver(t_G, w_G, lambda);
% 
%         % Reconstruct solution
%         x_G = X(s, t_G, w_G, z_G, lambda);
% 
%         % Compute error
%         errors(n) = norm(x_G - x_ref, inf);
% 
%         % First n with sufficient accuracy
%         if errors(n) <= E_M(i)
% 
%             n_required(i) = n;
%             E_G(i) = errors(n);
%             break
% 
%         end
%     end
% end
% 
% % Display results
% Results = table(lambda_values',n_required,E_M,E_G, ...
%     'VariableNames',{'Lambda','RequiredNodes', ...
%     'MidpointError','GaussianError'});
% 
% disp(Results);