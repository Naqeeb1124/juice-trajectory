function q = add_manoeuvre(sol, q_old, t, direction)
ev = events_from_solution(sol);
new = struct('type', 'dsm', 't', t, 'body', 1, 'state', 2e-3 * direction / norm(direction), 'position', [], 'back', 0, 'forward', 0);
at = find([ev.t] > t, 1);
ev = [ev(1:at - 1) new ev(at:end)];
set = q_old.settings;
grow = @(v, fill) [v(:, 1:at - 1) fill v(:, at:end)];
set.min_altitude = grow(set.min_altitude, 300);
set.max_altitude = grow(set.max_altitude, 1e7);
set.epoch_trust = grow(set.epoch_trust, 0.25);
set.burn_mass = grow(set.burn_mass, set.wet_mass);
set.burn_rate = grow(set.burn_rate, zeros(3, 1));
set.epoch_window = grow(set.epoch_window, nan(2, 1));
q = match_problem(ev, set);
end
