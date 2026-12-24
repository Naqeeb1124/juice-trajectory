function [y, Phi, f0] = split_propagation(t0, y0, body, t1, options)
day = 86400;
f0 = [y0(4:6); nbody_acceleration_mex(t0, y0(1:3), y0(4:6), body, options, false)];
Y = [y0; reshape([eye(6) zeros(6, 1)], 42, 1)];
t = t0;
if body ~= 1
    span = 5 * day;
    if body == 5
        span = 0.7 * day;
    elseif body == 7
        span = 60 * day;
    end
    ts = t0 + sign(t1 - t0) * min(span, abs(t1 - t0));
    [~, Y] = propagate_nbody_mex(t0, Y, ts, body, options, 1e-13, 1e-7, 0);
    Y(1:6) = to_center(Y(1:6), ts, body, 1);
    t = ts;
end
if abs(t1 - t) > 0
    [~, Y] = propagate_nbody_mex(t, Y, t1, 1, options, 1e-13, 1e-7, 0);
end
y = Y(1:6);
Phi = reshape(Y(7:42), 6, 6);
end
