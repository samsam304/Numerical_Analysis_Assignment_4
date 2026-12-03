% Problem 2
x = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5];
y = [4.3, 6.2, 10.1, 13.5, 19.8, 22.6, 24.7, 29.2];

A = zeros(4, 4);
b = zeros(4, 1);

% Construct linear system 
for j = 1:4
    for k = 1:4
        A(j, k) = sum(x.^(j + k - 2));
    end
    b(j) = sum(y .* x.^(j - 1));
end

coeff = GaussianElimination(A, b);

disp(coeff)

f = @(x) coeff(1) + coeff(2)*x + coeff(3)*x.^2 + coeff(4)*x.^3;

% Plot f
fplot(f, 'b', 'LineWidth', 2);
hold on;

% Plot points
plot(x, y, 'r.', 'MarkerSize', 15);

grid on
xlabel('x')
ylabel('y')
title('Least Square Polynomial');

xlim([0, 5]);
ylim([0, 32]);

hold off;

% exportgraphics(gcf, ...
%     'prog4_2.png', ...
%     'ContentType','auto');