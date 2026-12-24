function [w, d_scale] = dynamic_frequency(t, y)
persistent mu
if isempty(mu)
    E = load('ephemeris.mat', 'mu');
    mu = E.mu;
end
rs = ephemeris_mex(t, 1);
best = 0;
total = 0;
d_scale = norm(y(1:3));
for b = 1:10
    d = norm(y(1:3) - (ephemeris_mex(t, b) - rs));
    f = mu(b) / d^3;
    total = total + f;
    if f > best
        best = f;
        d_scale = d;
    end
end
w = sqrt(total);
end
