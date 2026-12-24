function describe_nbody(sol, info)
E = load('ephemeris.mat', 'mu', 'radius');
fprintf('dv %.2f m/s arrival V-infinity %.4f km/s cost %.6f optimality %.1e gap %.1e km flag %d iterations %d\n', ...
    1e3 * info.dv, info.arrival_vinf, info.cost, info.optimality, info.position_gap, info.flag, info.iterations);
names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter'};
for e = 1:numel(sol.events)
    ev = sol.events(e);
    y = to_center(sol.states(:, e), ev.t, 1, ev.body);
    switch ev.type
        case 'dsm'
            extra = sprintf('%.2f m/s', 1e3 * norm(sol.dv(:, e)));
        otherwise
            r = norm(y(1:3));
            v = sqrt(dot(y(4:6), y(4:6)) - 2 * E.mu(ev.body) / r);
            extra = sprintf('altitude %.1f km  V-infinity %.4f km/s', r - E.radius(ev.body), v);
    end
    fprintf('  %-8s %-8s %s  %s\n', ev.type, names{ev.body}, cspice_et2utc(ev.t, 'C', 0), extra);
end
end
