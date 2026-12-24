function d = arc_differences(r, flight)
t = flight.epoch + r.record(:, 1);
edges = [flight.epoch + 86400, flight.slot_time, flight.epoch + flight.stop_time];
d = nan(1, numel(edges) - 1);
for k = 1:numel(edges) - 1
    inside = find(t > edges(k) + 2 * 3600 & t < edges(k + 1) - 600);
    if numel(inside) < 2
        continue
    end
    a = inside(1);
    b = inside(end);
    z = reference_arc(t(a), r.record(a, 2:7).', t(b), flight);
    d(k) = norm(z(1:3) - r.record(b, 2:4).');
end
d = d(~isnan(d));
end

function y = reference_arc(t0, y, t1, flight)
near = find(flight.target_time > t0 & flight.target_time < t1, 1);
t = t0;
if ~isempty(near)
    enter = max(t0, flight.target_time(near) - 6 * 86400);
    leave = min(t1, flight.target_time(near) + 6 * 86400);
    enter = flight.epoch + ceil((enter - flight.epoch) / flight.step) * flight.step;
    if enter > t0
        [~, y] = propagate_nbody_mex(t0, y, enter, 1, flight.force_options, 1e-13, 1e-8, 0);
    end
    t = enter;
    centre = 1;
    while t < leave
        bodies = all_bodies_mex(t);
        next = select_centre(y(1:3) + bodies(:, centre), bodies, centre);
        y = to_center(y, t, centre, next);
        centre = next;
        stop = min(t + flight.step, leave);
        [~, y] = propagate_nbody_mex(t, y, stop, centre, flight.force_options, 1e-13, 1e-8, 0);
        t = stop;
    end
    y = to_center(y, t, centre, 1);
end
if t1 > t
    [~, y] = propagate_nbody_mex(t, y, t1, 1, flight.force_options, 1e-13, 1e-8, 0);
end
end
