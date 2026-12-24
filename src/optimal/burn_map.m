function [y_after, burn] = burn_map(t, y, dv, rate, engine, options)
c = engine.isp * 9.80665e-3;
size_dv = norm(dv);
mass_flow = engine.thrust / (c * 1e3);
final_mass = engine.mass * exp(-size_dv / c);
duration = (engine.mass - final_mass) / mass_flow;
burn = struct('duration', duration, 'final_mass', final_mass, 'start', t - duration / 2, 'stop', t + duration / 2);
if size_dv < 1e-9
    y_after = y;
    y_after(4:6) = y(4:6) + dv;
    return
end
direction = dv / size_dv;
n = max(4, ceil(duration / 600));
h = duration / n;
[~, z] = propagate_nbody_mex(t, y, t - duration / 2, 1, options, 1e-13, 1e-7, 0);
[A, B, C] = dop853_tableau();
for k = 1:n
    t0 = t - duration / 2 + (k - 1) * h;
    K = zeros(6, 12);
    for s = 1:12
        zs = z + h * K(:, 1:s - 1) * A(s, 1:s - 1).';
        ts = t0 + C(s) * h;
        u = direction + rate * (ts - t);
        mass = engine.mass - mass_flow * (ts - t + duration / 2);
        a = nbody_acceleration_mex(ts, zs(1:3), zs(4:6), 1, options, false);
        K(:, s) = [zs(4:6); a + engine.thrust * 1e-3 / mass * u / norm(u)];
    end
    z = z + h * K * B.';
end
[~, y_after] = propagate_nbody_mex(t + duration / 2, z, t, 1, options, 1e-13, 1e-7, 0);
end
