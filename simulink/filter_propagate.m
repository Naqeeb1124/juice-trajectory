function [x, S] = filter_propagate(x, S, t0, t1, options, noise)
if t1 <= t0
    return
end
o = options;
o(1) = options(1) * x(7);
[~, Y] = propagate_nbody(t0, [x(1:6); reshape([eye(6) zeros(6, 1)], 42, 1)], t1, 1, o, 1e-12, 1e-6, 0);
x(1:6) = Y(1:6);
Phi = reshape(Y(7:48), 6, 7);
F = eye(10);
F(1:6, 1:6) = Phi(:, 1:6);
F(1:6, 7) = Phi(:, 7) * options(1);
dt = t1 - t0;
q = noise(1) * sqrt(dt / 86400);
G = zeros(10, 4);
G(1:3, 1:3) = eye(3) * q * dt / 2;
G(4:6, 1:3) = eye(3) * q;
G(7, 4) = noise(2) * sqrt(dt / (30 * 86400));
[~, R] = qr([F * S, G].', 0);
S = R(1:10, 1:10).';
end
