function r = summarise_flight(out, flight)
r.record = rows_in_time(out.six_hour_record, 24);
r.flyby = rows_in_time(out.flyby_record, 11);
r.burns = rows_in_time(out.manoeuvre_record, 12);
r.total_dv = r.record(end, 8);
bodies = [3 4 5 7];
targets = [flight.target_body(1) 4 flight.target_body(2:end)];
times = [flight.target_time(1) flight.target_time(1) + 86400 flight.target_time(2:end)];
index = [1 0 2:numel(flight.target_body)];
t = flight.epoch + r.flyby(:, 1);
for k = 1:numel(targets)
    column = 7 + find(bodies == targets(k));
    near = find(abs(t - times(k)) < 6 * 86400);
    r.encounter(k) = struct('body', targets(k), 'time', NaN, 'altitude', NaN, 'time_error', NaN, 'bplane_error', nan(3, 1), 'distance_at_plan', NaN);
    if isempty(near)
        [~, j] = min(abs(flight.epoch + r.record(:, 1) - times(k)));
        [p, ~] = body_from_sun(flight.epoch + r.record(j, 1), targets(k));
        r.encounter(k).distance_at_plan = norm(r.record(j, 2:4).' - p);
        continue
    end
    [d, j] = min(r.flyby(near, column));
    j = near(j);
    [p, v] = body_from_sun(t(j), targets(k));
    y = r.flyby(j, 2:7).' - [p; v];
    r.encounter(k).time = t(j);
    r.encounter(k).altitude = d - flight.radius(targets(k));
    r.encounter(k).time_error = t(j) - times(k);
    if index(k) > 0
        b = bplane_target(y, flight.mu(targets(k)));
        r.encounter(k).bplane_error = b - flight.target_bplane(:, index(k)) + [0; 0; t(j) - times(k)];
    end
end
end

function a = rows_in_time(a, width)
if ndims(a) == 3
    a = reshape(a, size(a, 1) * size(a, 2), []).';
end
if size(a, 2) ~= width
    a = a.';
end
end

function [p, v] = body_from_sun(t, b)
[rs, vs] = ephemeris_mex(t, 1);
[rb, vb] = ephemeris_mex(t, b);
p = rb - rs;
v = vb - vs;
end
