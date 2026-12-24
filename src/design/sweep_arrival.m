function rows = sweep_arrival(offsets)
root = setup_project();
load_kernels();
S = load(fullfile(root, 'build', 'nbody_fixed.mat'));
q = S.q;
x = S.x;
n = numel(q.ev);
day = 86400;
start = q.t_ref(n) + x(q.index{n}(1)) * day;
E = load('ephemeris.mat', 'mu');
periapsis = q.settings.jupiter_periapsis * 71492;
bound = sqrt(2 * E.mu(7) * (1 / periapsis - 1 / (254 * 71492)));
is_burn = strcmp({q.ev.type}, 'dsm');
rows = nan(numel(offsets), 5 + n);
for k = 1:numel(offsets)
    arrival = start + offsets(k) * day;
    x(q.index{n}(1)) = (arrival - q.t_ref(n)) / day;
    p = q;
    p.x0 = x;
    p.settings.freeze = [q.index{1}(1) q.index{n}(1)];
    [x, gap] = close_gaps(p, false);
    if ~gap.converged
        break
    end
    p = q;
    p.settings.epoch_window(:, n) = arrival;
    [x, info] = optimize_match(p, x, 40);
    dates = q.t_ref + arrayfun(@(e) x(q.index{e}(1)), 1:n) * day;
    capture = sqrt(info.arrival_vinf^2 + 2 * E.mu(7) / periapsis) - bound;
    rows(k, :) = [offsets(k), 1e3 * info.dv, info.arrival_vinf, 1e3 * capture, info.position_gap, dates];
    fprintf('%s burn %7.2f m/s V-infinity %.4f km/s capture %7.2f m/s sum %7.2f m/s gap %.1e km optimality %.1e\n', ...
        cspice_et2utc(arrival, 'C', 0), 1e3 * info.dv, info.arrival_vinf, 1e3 * capture, 1e3 * (info.dv + capture), info.position_gap, info.optimality);
end
end
