function [m, M, y_end] = target_error(t, y, target, options)
E = coder.load('ephemeris.mat', 'mu');
mu = E.mu(target.body);
Y0 = [y; reshape([eye(6) zeros(6, 1)], 42, 1)];
t_switch = target.time - 5 * 86400;
if target.body == 5
    t_switch = target.time - 0.7 * 86400;
elseif target.body == 7
    t_switch = target.time - 60 * 86400;
end
if t < t_switch
    [~, Y] = propagate_nbody(t, Y0, t_switch, 1, options, 1e-12, 1e-6, 0);
    ts = t_switch;
else
    Y = Y0;
    ts = t;
end
[rb, vb] = ephemeris(ts, target.body);
[rs, vs] = ephemeris(ts, 1);
Y(1:3) = Y(1:3) + rs - rb;
Y(4:6) = Y(4:6) + vs - vb;
if target.time > ts
    [~, Y] = propagate_nbody(ts, Y, target.time, target.body, options, 1e-12, 1e-6, 0);
end
y_end = Y(1:6);
Phi = reshape(Y(7:42), 6, 6);
m = bplane_target(y_end, mu);
G = zeros(3, 6);
for k = 1:6
    h = 1e-2;
    if k > 3
        h = 1e-6;
    end
    d = zeros(6, 1);
    d(k) = h;
    G(:, k) = (bplane_target(y_end + d, mu) - bplane_target(y_end - d, mu)) / (2 * h);
end
M = G * Phi;
end
