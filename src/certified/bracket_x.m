function [X, state] = bracket_x(L, T, N, b)
n = numel(L.lo);
state = ones(n, 1);
top = 0.985;
lo = -0.9999 * ones(n, 1);
hi = top * ones(n, 1);
if N > 0
    [m, w] = minimum_x(L.hi, N);
    [m2, w2] = minimum_x(L.lo, N);
    lower = time_interval(enclosure(m - w, m + w), enclosure(L.hi), N);
    upper = time_interval(enclosure(m2), enclosure(L.lo), N);
    state(T.hi < lower.lo) = 0;
    straddle = state == 1 & ~(T.lo > upper.hi);
    state(straddle) = 2;
    if b == 1
        hi = max(m, m2) + max(w, w2);
    else
        lo = min(m, m2) - max(w, w2);
    end
end
increasing = N > 0 && b == 2;
if increasing
    a = solve_x(L.lo, T.lo, N, lo, hi, 1);
    c = solve_x(L.hi, T.hi, N, lo, hi, 1);
else
    a = solve_x(L.hi, T.hi, N, lo, hi, -1);
    c = solve_x(L.lo, T.lo, N, lo, hi, -1);
end
xlo = a;
xhi = c;
okl = false(n, 1);
okh = false(n, 1);
d = 1e-13;
for k = 1:12
    p = max(a - d, -0.99999);
    q = min(c + d, 0.99);
    if increasing
        tl = time_interval(enclosure(p), enclosure(L.lo), N);
        th = time_interval(enclosure(q), enclosure(L.hi), N);
        gl = tl.hi <= T.lo;
        gh = th.lo >= T.hi;
    else
        tl = time_interval(enclosure(p), enclosure(L.hi), N);
        th = time_interval(enclosure(q), enclosure(L.lo), N);
        gl = tl.lo >= T.hi;
        gh = th.hi <= T.lo;
    end
    new = gl & ~okl;
    xlo(new) = p(new);
    okl = okl | gl;
    new = gh & ~okh;
    xhi(new) = q(new);
    okh = okh | gh;
    d = d * 10;
end
s = state == 2;
if increasing
    xlo(s) = lo(s);
    okl(s) = true;
elseif N > 0
    xhi(s) = hi(s);
    okh(s) = true;
end
state(state > 0 & ~(okl & okh)) = 3;
X = enclosure(min(xlo, xhi), max(xlo, xhi));
end

function [m, w] = minimum_x(lambda, N)
lo = -0.5 * ones(size(lambda));
hi = 0.9 * ones(size(lambda));
for k = 1:60
    x = 0.5 * (lo + hi);
    T = time_float(x, lambda, N);
    y = sqrt(1 - lambda.^2 .* (1 - x.^2));
    g = 3 * T .* x - 2 + 2 * lambda.^3 .* x ./ y;
    lo(g < 0) = x(g < 0);
    hi(g >= 0) = x(g >= 0);
end
m = 0.5 * (lo + hi);
w = 1e-6 * ones(size(m));
end

function x = solve_x(lambda, T, N, lo, hi, slope)
for k = 1:58
    x = 0.5 * (lo + hi);
    f = (time_float(x, lambda, N) - T) * slope;
    lo(f < 0) = x(f < 0);
    hi(f >= 0) = x(f >= 0);
end
x = 0.5 * (lo + hi);
end
