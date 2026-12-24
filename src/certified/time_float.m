function T = time_float(x, lambda, N)
u = 1 - x.^2;
y = sqrt(1 - lambda.^2 .* u);
psi = atan2(sqrt(u) .* (y - lambda .* x), x .* y + lambda .* u);
T = ((psi + N * pi) ./ sqrt(u) - x + lambda .* y) ./ u;
end
