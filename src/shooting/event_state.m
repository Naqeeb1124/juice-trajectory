function y = event_state(kind, p, body, settings)
persistent mu radius
if isempty(mu)
    E = load('ephemeris.mat', 'mu', 'radius');
    mu = E.mu;
    radius = E.radius;
end
switch kind
    case 'launch'
        y = launch_state(p(1:3), settings.launch_altitude);
    case 'flyby'
        vin = p(1:3);
        s = norm(vin);
        i1 = vin / s;
        [a, b] = tangent_basis(p(6:8));
        w = p(6:8) + p(4) * a + p(5) * b;
        vout = s * w / norm(w);
        half = 0.5 * atan2(norm(cross(vin, vout)), dot(vin, vout));
        if body == 0
            m = settings.mu;
        else
            m = mu(body);
        end
        rp = m / s^2 * (1 / sin(half) - 1);
        y = periapsis_state(vin, vout, rp, m);
    case 'arrival'
        vi = p(1:3);
        rp = settings.jupiter_periapsis * 71492;
        pole = [-0.0146; -0.0357; 0.9993];
        n = pole - dot(pole, vi) * vi / dot(vi, vi);
        n = n / norm(n);
        ecc = 1 + rp * dot(vi, vi) / mu(7);
        half = asin(1 / ecc);
        vo = cos(2 * half) * vi + sin(2 * half) * cross(n, vi);
        y = periapsis_state(vi, vo, rp, mu(7));
end
end

function [a, b] = tangent_basis(u)
k = [0; 0; 1];
if abs(u(3)) > 0.9
    k = [1; 0; 0];
end
a = cross(u, k);
a = a / norm(a);
b = cross(u, a);
end
