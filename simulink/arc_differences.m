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
    [~, z] = propagate_nbody_mex(t(a), r.record(a, 2:7).', t(b), 1, flight.force_options, 1e-13, 1e-7, 0);
    d(k) = norm(z(1:3) - r.record(b, 2:4).');
end
d = d(~isnan(d));
end
