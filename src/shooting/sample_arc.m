function [t, Y] = sample_arc(t0, y0, t1, options, kappa, kepler_only)
direction = sign(t1 - t0);
t = t0;
Y = y0;
y = y0;
while (t1 - t(end)) * direction > 1e-3
    w = dynamic_frequency(t(end), y);
    h = min(kappa / w, 20 * 86400);
    trial = t(end) + direction * h;
    if kepler_only
        [r, v] = kepler_propagate(y(1:3), y(4:6), direction * h, 132712440041.27942);
        yt = [r; v];
    else
        [~, yt] = propagate_nbody_mex(t(end), y, trial, 1, options, 1e-12, 1e-6, 0);
    end
    w2 = dynamic_frequency(trial, yt);
    h = min(h, kappa / w2);
    remaining = abs(t1 - t(end));
    if remaining < 1.5 * h
        if remaining > h
            h = remaining / 2;
        else
            h = remaining;
        end
    end
    tn = t(end) + direction * h;
    if kepler_only
        [r, v] = kepler_propagate(y(1:3), y(4:6), tn - t(end), 132712440041.27942);
        y = [r; v];
    else
        [~, y] = propagate_nbody_mex(t(end), y, tn, 1, options, 1e-12, 1e-6, 0);
    end
    t(end + 1) = tn;
    Y(:, end + 1) = y;
end
t(end) = t1;
if direction < 0
    t = fliplr(t);
    Y = fliplr(Y);
end
end
