function [acc, dadr, dadv, dadb] = nbody_acceleration(t, r, v, center, options, partials)
c_light = 299792.458;
AU = 149597870.7;
E = coder.load('ephemeris.mat', 'mu');
P = zeros(3, 10);
[rc, vc] = ephemeris(t, center);
sun_velocity = zeros(3, 1);
for b = 1:10
    [p, w] = ephemeris(t, b);
    P(:, b) = p - rc;
    if b == 1
        sun_velocity = w - vc;
    end
end
acc = zeros(3, 1);
dadr = zeros(3, 3);
dadv = zeros(3, 3);
dadb = zeros(3, 1);
I = eye(3);
for b = 1:10
    if options(2) == 0 && b == 5
        continue
    end
    d = r - P(:, b);
    n2 = dot(d, d);
    n = sqrt(n2);
    acc = acc - E.mu(b) * d / (n2 * n);
    if partials
        dadr = dadr + E.mu(b) / (n2 * n) * (3 * (d * d.') / n2 - I);
    end
    if b ~= center
        p = P(:, b);
        np = norm(p);
        acc = acc - E.mu(b) * p / np^3;
    end
end
d = r - P(:, 1);
n = norm(d);
beta = options(1);
srp = 1361 / (c_light * 1e3) * 1e-3 * AU^2;
acc = acc + beta * srp * d / n^3;
if partials
    dadr = dadr + beta * srp / n^3 * (I - 3 * (d * d.') / n^2);
    dadb = srp * d / n^3;
end
if options(3) ~= 0
    u = v - sun_velocity;
    mu = E.mu(1);
    c2 = c_light^2;
    k = mu / (c2 * n^3);
    A = 4 * mu / n - dot(u, u);
    B = 4 * dot(d, u);
    acc = acc + k * (A * d + B * u);
    if partials
        dadr = dadr + k * (A * I - 4 * mu / n^3 * (d * d.') + 4 * (u * u.')) - 3 * k / n^2 * (A * d + B * u) * d.';
        dadv = dadv + k * (-2 * d * u.' + B * I + 4 * u * d.');
    end
end
end
