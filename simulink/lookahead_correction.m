function [dv, saved] = lookahead_correction(t, y, direct, reference, index, planned, flight, options)
dv = direct;
saved = 0;
next = 1;
for k = 1:numel(flight.slot_time)
    if flight.slot_target(k) == index + 1
        next = k;
        break
    end
end
t_clean = flight.slot_time(next);
[ok, second, D] = later_cost(t, y, dv, index, t_clean, planned, flight, options);
cost = Inf;
if ok
    cost = norm(dv - reference) + norm(second);
end
[ok_hold, second_hold, D_hold] = later_cost(t, y, reference, index, t_clean, planned, flight, options);
if ok_hold && norm(second_hold) < cost
    dv = reference;
    second = second_hold;
    D = D_hold;
    cost = norm(second_hold);
end
if isinf(cost)
    return
end
start_cost = cost;
for it = 1:10
    A = [eye(3); D];
    step = -(A \ [dv - reference; second]);
    if any(isnan(step))
        break
    end
    if norm(step) > 0.02
        step = step * 0.02 / norm(step);
    end
    accepted = false;
    gain = 0;
    a = 1;
    for ls = 1:6
        trial = dv + a * step;
        [ok, s, E] = later_cost(t, y, trial, index, t_clean, planned, flight, options);
        if ok && norm(trial - reference) + norm(s) < cost
            accepted = true;
            gain = cost - norm(trial - reference) - norm(s);
            dv = trial;
            second = s;
            D = E;
            cost = cost - gain;
            break
        end
        a = a / 3;
    end
    if ~accepted || gain < 1e-6
        break
    end
end
saved = start_cost - cost;
end

function [ok, second, D] = later_cost(t, y, dv, index, t_clean, planned, flight, options)
ok = false;
second = zeros(3, 1);
D = zeros(3);
body = flight.target_body(index);
time = flight.target_time(index);
centre = body;
if body == 5
    centre = 4;
end
lead = 5 * 86400;
z = y;
z(4:6) = z(4:6) + dv;
Y = [z; reshape([eye(6) zeros(6, 1)], 42, 1)];
ts = t;
if planned
    [~, Y] = propagate_nbody(ts, Y, flight.planned_time, 1, options, 1e-12, 1e-6, 0);
    Y(4:6) = Y(4:6) + flight.planned_dv;
    ts = flight.planned_time;
end
if ts < time - lead
    [~, Y] = propagate_nbody(ts, Y, time - lead, 1, options, 1e-12, 1e-6, 0);
    ts = time - lead;
end
Y = shift_centre(Y, ts, 1, centre);
[~, Y] = propagate_nbody(ts, Y, time, centre, options, 1e-12, 1e-6, 0);
X = shift_centre(Y, time, centre, body);
r = X(1:3);
v = X(4:6);
h = cross(r, v);
e = cross(v, h) / flight.mu(body) - r / norm(r);
periapsis = dot(h, h) / flight.mu(body) / (1 + norm(e));
if ~(periapsis > flight.radius(body) + 300)
    return
end
[~, Y, ~, ~, closest] = propagate_nbody(time, Y, time + lead, centre, options, 1e-12, 1e-6, 4 * (body == 5));
if body == 5 && ~(norm(closest(1:3)) > flight.radius(4) + flight.minimum_perigee)
    return
end
Y = shift_centre(Y, time + lead, centre, 1);
[~, Y] = propagate_nbody(time + lead, Y, t_clean, 1, options, 1e-12, 1e-6, 0);
if any(isnan(Y))
    return
end
Phi = reshape(Y(7:42), 6, 6);
[second, ~, ok] = compute_correction(t_clean, Y(1:6), zeros(3, 1), flight.target_body(index + 1), flight.target_time(index + 1), ...
    flight.target_bplane(:, index + 1), false, flight, options);
if ~ok
    return
end
w = Y(1:6);
w(4:6) = w(4:6) + second;
[~, M] = target_error(t_clean, w, flight.target_body(index + 1), flight.target_time(index + 1), false, flight, options);
D = -M(:, 4:6) \ (M * Phi(:, 4:6));
end

function Y = shift_centre(Y, t, a, b)
[ra, va] = ephemeris(t, a);
[rb, vb] = ephemeris(t, b);
Y(1:3) = Y(1:3) + ra - rb;
Y(4:6) = Y(4:6) + va - vb;
end
