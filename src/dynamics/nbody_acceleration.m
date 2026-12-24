function [acc, dadr, dadv, dadb] = nbody_acceleration(t, r, v, center, options, partials)
c_light = 299792.458;
AU = 149597870.7;
J2 = 1.08262668e-3;
R_earth = 6378.1366;
pole = [0; 0.397777155931914; 0.917482062069182];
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
srp = 1361 / (c_light * 1e3) * 1e-3 * AU^2;
acc = acc + options(1) * srp * d / n^3;
if partials
    dadr = dadr + options(1) * srp / n^3 * (I - 3 * (d * d.') / n^2);
    dadb = srp * d / n^3;
end
if center ~= 1
    acc = acc - relativistic_term(-P(:, 1), -sun_velocity, E.mu(1), c_light);
end
if options(3) ~= 0
    u = v - sun_velocity;
    mu = E.mu(1);
    acc = acc + relativistic_term(d, u, mu, c_light);
    if partials
        k = mu / (c_light^2 * n^3);
        A = 4 * mu / n - dot(u, u);
        B = 4 * dot(d, u);
        dadr = dadr + k * (A * I - 4 * mu / n^3 * (d * d.') + 4 * (u * u.')) - 3 * k / n^2 * (A * d + B * u) * d.';
        dadv = dadv + k * (-2 * d * u.' + B * I + 4 * u * d.');
    end
end
if options(4) ~= 0
    d = r - P(:, 4);
    n2 = dot(d, d);
    n = sqrt(n2);
    if n < 2e6
        z = dot(d, pole);
        k = 1.5 * J2 * E.mu(4) * R_earth^2;
        n5 = n2^2 * n;
        n7 = n5 * n2;
        acc = acc + k * ((5 * z^2 / n7 - 1 / n5) * d - 2 * z / n5 * pole);
        if partials
            g = 5 * z^2 / n7 - 1 / n5;
            dg = 10 * z / n7 * pole + (5 / n7 - 35 * z^2 / (n7 * n2)) * d;
            dadr = dadr + k * (g * I + d * dg.' - 2 / n5 * (pole * pole.') + 10 * z / n7 * (pole * d.'));
        end
    end
end
end

function a = relativistic_term(d, u, mu, c_light)
n = norm(d);
a = mu / (c_light^2 * n^3) * ((4 * mu / n - dot(u, u)) * d + 4 * dot(d, u) * u);
end
