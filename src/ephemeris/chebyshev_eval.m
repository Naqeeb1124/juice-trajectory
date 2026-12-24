function [r, v] = chebyshev_eval(t0, h, coef, t)
n = size(coef, 1);
m = size(coef, 3);
j = floor((t - t0) / h) + 1;
j = min(max(j, 1), m);
s = 2 * ((t - t0) - (j - 1) * h) / h - 1;
r = zeros(3, 1);
v = zeros(3, 1);
for a = 1:3
    b1 = 0;
    b2 = 0;
    d1 = 0;
    d2 = 0;
    for k = n:-1:2
        d0 = 2 * s * d1 - d2 + 2 * b1;
        d2 = d1;
        d1 = d0;
        b0 = 2 * s * b1 - b2 + coef(k, a, j);
        b2 = b1;
        b1 = b0;
    end
    r(a) = s * b1 - b2 + coef(1, a, j);
    v(a) = (s * d1 - d2 + b1) * 2 / h;
end
end
