function [x, T] = lambert_minimum_time(lambda, N)
lo = -1 + 1e-12;
hi = 1 - 1e-12;
x = 0;
for k = 1:100
    [T, dT, d2T, d3T] = lambert_time(x, lambda, N);
    if dT < 0
        lo = x;
    else
        hi = x;
    end
    xn = x - 2 * dT * d2T / (2 * d2T^2 - dT * d3T);
    if ~(xn > lo && xn < hi)
        xn = 0.5 * (lo + hi);
    end
    if abs(xn - x) < 1e-14 || dT == 0
        x = xn;
        break
    end
    x = xn;
end
T = lambert_time(x, lambda, N);
end
