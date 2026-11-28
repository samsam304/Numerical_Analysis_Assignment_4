%% Problem 1(b)
a = 0;
b = 1;
f = @(x) x.^2;
K = @(x,t) exp(abs(x-t));

n = 8;
h = (b-a)/n;

% Generate quadrature nodes
x = linspace(a,b,n+1);

% Define composite trapezoidal weights
w = h*ones(n+1,1);
w(1) = h/2;
w(end) = h/2;

% Initialize coefficient matrix and RHS vector
A = zeros(n+1,n+1);
B = zeros(n+1,1);

% Construct linear system
for i = 1:n+1

    B(i) = f(x(i));

    for j = 1:n+1

        A(i,j) = -w(j)*K(x(i),x(j));

        if i == j
            A(i,j) = A(i,j) + 1;
        end

    end
end

% Solve linear system
u = GaussianElimination(A,B);

fprintf("\nx_i and u(x_i) for trapezoid\n")
disp([x',u]);

%% Problem 1(c)
a = 0;
b = 1;
f = @(x) x.^2;
K = @(x,t) exp(abs(x-t));

n = 8;
h = (b-a)/n;

% Generate quadrature nodes
x = linspace(a,b,n+1);

% Define Simpsons weights
w = zeros(n+1,1);

w(1) = h/3;         % Endpoint weights
w(end) = h/3;

w(2:2:n) = 4*h/3;   % Odd mathematical indices

w(3:2:n-1) = 2*h/3; % Even mathematical indices

% Initialize coefficient matrix and RHS vector
A = zeros(n+1,n+1);
B = zeros(n+1,1);

% Construct linear system
for i = 1:n+1

    B(i) = f(x(i));

    for j = 1:n+1

        A(i,j) = -w(j)*K(x(i),x(j));

        if i == j
            A(i,j) = A(i,j) + 1;
        end

    end
end

% Solve linear system
u = GaussianElimination(A,B);

fprintf("\nx_i and u(x_i) for Simpsons\n")
disp([x',u]);