function [T, dT, d2T, d3T] = lambert_time(x, lambda, N)
u = 1 - x^2;
y = sqrt(1 - lambda^2 * u);
if abs(x - 1) < 0.05
    eta = y - lambda * x;
    S1 = 0.5 * (1 - lambda - x * eta);
    Q = 4 / 3 * hypergeometric_3_1_52(S1);
    T = 0.5 * (eta^3 * Q + 4 * lambda * eta);
    if N > 0
        T = T + N * pi / abs(u)^1.5;
    end
elseif u > 0
    psi = atan2(sqrt(u) * (y - lambda * x), x * y + lambda * u);
    T = ((psi + N * pi) / sqrt(u) - x + lambda * y) / u;
else
    psi = asinh(sqrt(-u) * (y - lambda * x));
    T = (psi / sqrt(-u) - x + lambda * y) / u;
end
if nargout > 1
    if abs(u) < 1e-9
        dT = 0.4 * (lambda^5 - 1);
        d2T = NaN;
        d3T = NaN;
    else
        dT = (3 * T * x - 2 + 2 * lambda^3 * x / y) / u;
        d2T = (3 * T + 5 * x * dT + 2 * (1 - lambda^2) * lambda^3 / y^3) / u;
        d3T = (7 * x * d2T + 8 * dT - 6 * (1 - lambda^2) * lambda^5 * x / y^5) / u;
    end
end
end

function F = hypergeometric_3_1_52(z)
F = 1;
term = 1;
for j = 0:200
    term = term * (3 + j) * (1 + j) / (2.5 + j) * z / (j + 1);
    F = F + term;
    if abs(term) < 1e-17
        break
    end
end
end
