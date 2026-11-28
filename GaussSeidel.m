% Gauss-Seidel Method
function [x, k] = GaussSeidel(A, b, x0, TOL, N)

n = size(A, 1);
x = zeros(n, 1);

k = 1;

while k <= N

    % Compute new approximation
    for i = 1:n

        s1 = 0;
        s2 = 0;

        % Sum using current approximation
        for j = 1:i-1
            s1 = s1 + A(i,j)*x(j);
        end

        % Sum using previous approximation
        for j = i+1:n
            s2 = s2 + A(i,j)*x0(j);
        end

        x(i) = (b(i) - s1 - s2)/A(i,i);

    end

    % Check convergence
    if norm(x - x0, inf) < TOL
        return;
    end

    k = k + 1;

    % Update approximation
    x0 = x;

end

% Maximum iterations exceeded
error('Maximum number of iterations exceeded.');

end