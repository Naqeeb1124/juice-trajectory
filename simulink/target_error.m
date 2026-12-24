function [m, M] = target_error(t, y, body, time, planned, flight, options)
Y = [y; reshape([eye(6) zeros(6, 1)], 42, 1)];
ts = t;
if planned
    [~, Y] = propagate_nbody(t, Y, flight.planned_time, 1, options, 1e-12, 1e-6, 0);
    Y(4:6) = Y(4:6) + flight.planned_dv;
    ts = flight.planned_time;
end
lead = 5 * 86400;
if body == 5
    lead = 0.7 * 86400;
elseif body == 7
    lead = 60 * 86400;
end
if ts < time - lead
    [~, Y] = propagate_nbody(ts, Y, time - lead, 1, options, 1e-12, 1e-6, 0);
    ts = time - lead;
end
[rb, vb] = ephemeris(ts, body);
[rs, vs] = ephemeris(ts, 1);
Y(1:3) = Y(1:3) + rs - rb;
Y(4:6) = Y(4:6) + vs - vb;
if time > ts
    [~, Y] = propagate_nbody(ts, Y, time, body, options, 1e-12, 1e-6, 0);
end
Phi = reshape(Y(7:42), 6, 6);
mu = flight.mu(body);
m = bplane_target(Y(1:6), mu);
G = zeros(3, 6);
for k = 1:6
    h = 1e-2;
    if k > 3
        h = 1e-6;
    end
    d = zeros(6, 1);
    d(k) = h;
    G(:, k) = (bplane_target(Y(1:6) + d, mu) - bplane_target(Y(1:6) - d, mu)) / (2 * h);
end
M = G * Phi;
end
