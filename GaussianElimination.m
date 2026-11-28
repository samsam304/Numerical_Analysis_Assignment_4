% Gaussian Elimination
function x = GaussianElimination(A, b)

n = size(A, 1);
Ab = [A, b];
x = zeros(n, 1);

% Elimination process
for i = 1:n-1

    % Find the first nonzero pivot
    p = i;
    while p <= n && Ab(p,i) == 0
        p = p + 1;
    end

    if p > n
        error('No unique solution exists.');
    end

    % Row interchange
    if p ~= i
        Ab([i,p],:) = Ab([p,i],:);
    end

    % Eliminate entries below the pivot
    for j = i+1:n

        % Compute multiplier
        mji = Ab(j,i)/Ab(i,i);

        % Row operation
        Ab(j,:) = Ab(j,:) - mji*Ab(i,:);

    end
end

% Check final diagonal entry
if Ab(n,n) == 0
    error('No unique solution exists.');
end

% Begin backward substitution
x(n) = Ab(n,n+1)/Ab(n,n);

% Complete backward substitution
for i = n-1:-1:1

    s = 0;

    for j = i+1:n
        s = s + Ab(i,j)*x(j);
    end

    x(i) = (Ab(i,n+1) - s)/Ab(i,i);

end

end