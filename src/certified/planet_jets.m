function [R, V] = planet_jets(body, t, which)
persistent E
if isempty(E)
    E = load('ephemeris.mat');
end
names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter'};
[p, d] = enclose(E.(names{body}), t);
[ps, ds] = enclose(E.Sun, t);
z = enclosure(zeros(size(t.lo)));
R = cell(1, 3);
V = cell(1, 3);
for k = 1:3
    r = p{k, 1} - ps{k, 1};
    v = p{k, 2} - ps{k, 2};
    a = p{k, 3} - ps{k, 3};
    if which == 1
        R{k} = enclosure_rate(r, v, z);
        V{k} = enclosure_rate(v, a, z);
    else
        R{k} = enclosure_rate(r, z, v);
        V{k} = enclosure_rate(v, z, a);
    end
end
end

function [out, c] = enclose(S, t)
n = size(S.coef, 1);
m = size(S.coef, 3);
c = 0.5 * (t.lo + t.hi);
j = min(max(floor((c - S.t0) / S.h) + 1, 1), m);
if any(floor((t.lo - S.t0) / S.h) ~= floor((t.hi - S.t0) / S.h) & t.hi > S.t0 + j * S.h)
    crossing = true;
else
    crossing = false;
end
x = 2 * ((c - S.t0) - (j - 1) * S.h) / S.h - 1;
scale = 2 / S.h;
order = (0:n - 1)';
top3 = order.^2 .* (order.^2 - 1) .* (order.^2 - 4) / 15;
top4 = top3 .* (order.^2 - 9) / 7;
[T, D1, D2, D3] = series(x(:).', n);
delta = enclosure(t.lo - c, t.hi - c);
delta = enclosure(delta.lo - 1e-6, delta.hi + 1e-6);
out = cell(3, 3);
for k = 1:3
    A = reshape(S.coef(:, k, j), n, []);
    p0 = sum(A .* T, 1).';
    p1 = sum(A .* D1, 1).' * scale;
    p2 = sum(A .* D2, 1).' * scale^2;
    p3 = sum(A .* D3, 1).' * scale^3;
    size0 = sum(abs(A), 1).';
    e = 200 * n^2 * eps;
    reach = 1 + 2 * max(abs(delta.hi)) / S.h * 2;
    b4 = sum(abs(A) .* abs(top4), 1).' * scale^4 * reach^n * 1.0;
    b3 = enclosure(p3 - b4 .* delta.hi - 1e-20, p3 + b4 .* delta.hi + 1e-20);
    e0 = e * size0;
    q2 = enclosure(p2 - e0 * scale^2, p2 + e0 * scale^2) + b3 .* delta;
    q1 = enclosure(p1 - e0 * scale, p1 + e0 * scale) + enclosure(p2 - e0 * scale^2, p2 + e0 * scale^2) .* delta + b3 .* square(delta) * 0.5;
    q0 = enclosure(p0 - e0, p0 + e0) + enclosure(p1 - e0 * scale, p1 + e0 * scale) .* delta ...
        + enclosure(p2 - e0 * scale^2, p2 + e0 * scale^2) .* square(delta) * 0.5 + b3 .* (delta .* square(delta)) * enclosure(1 / 6 - 1e-16, 1 / 6 + 1e-16);
    out{k, 1} = q0;
    out{k, 2} = q1;
    out{k, 3} = q2;
end
if crossing
    pad = [2e-4 1e-9 1e-13];
    for k = 1:3
        for i = 1:3
            out{k, i} = enclosure(out{k, i}.lo - pad(i), out{k, i}.hi + pad(i));
        end
    end
end
end

function [T, D1, D2, D3] = series(x, n)
T = zeros(n, numel(x));
D1 = T;
D2 = T;
D3 = T;
T(1, :) = 1;
T(2, :) = x;
D1(2, :) = 1;
for k = 3:n
    T(k, :) = 2 * x .* T(k - 1, :) - T(k - 2, :);
    D1(k, :) = 2 * T(k - 1, :) + 2 * x .* D1(k - 1, :) - D1(k - 2, :);
    D2(k, :) = 4 * D1(k - 1, :) + 2 * x .* D2(k - 1, :) - D2(k - 2, :);
    D3(k, :) = 6 * D2(k - 1, :) + 2 * x .* D3(k - 1, :) - D3(k - 2, :);
end
end
