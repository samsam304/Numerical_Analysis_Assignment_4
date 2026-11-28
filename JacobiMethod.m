% Jacobi Method
function [x, k] = JacobiMethod(A, b, x0, TOL, N)

n = size(A, 1);
x = zeros(n, 1);

k = 1;

while k <= N

    % Compute new approximation
    for i = 1:n
        
        s = 0;

        for j = 1:n
            if j ~= i
                s = s + A(i,j)*x0(j);
            end
        end

        x(i) = (b(i) - s)/A(i,i);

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