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
limit = flight.aim_limit(:, index);
[ok, second, D, shift, G] = later_cost(t, y, dv, index, t_clean, planned, flight, options);
cost = Inf;
if ok
    cost = norm(dv - reference) + norm(second) + excess(shift, limit, flight);
end
[ok_hold, second_hold, D_hold, shift_hold, G_hold] = later_cost(t, y, reference, index, t_clean, planned, flight, options);
if ok_hold && norm(second_hold) + excess(shift_hold, limit, flight) < cost
    dv = reference;
    second = second_hold;
    D = D_hold;
    shift = shift_hold;
    G = G_hold;
    cost = norm(second_hold) + excess(shift_hold, limit, flight);
end
if isinf(cost)
    return
end
start_cost = cost;
for it = 1:12
    step = bounded_step([eye(3); D], [dv - reference; second], G, shift, limit);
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
        [ok, s, E, moved, H] = later_cost(t, y, trial, index, t_clean, planned, flight, options);
        if ok
            trial_cost = norm(trial - reference) + norm(s) + excess(moved, limit, flight);
            if trial_cost < cost
                accepted = true;
                gain = cost - trial_cost;
                dv = trial;
                second = s;
                D = E;
                shift = moved;
                G = H;
                cost = trial_cost;
                break
            end
        end
        a = a / 3;
    end
    if ~accepted || gain < 1e-6
        break
    end
end
saved = start_cost - cost;
end

function c = excess(shift, limit, flight)
c = flight.excess_weight * sum(max(0, abs(shift) - limit));
end

function [ok, second, D, shift, G] = later_cost(t, y, dv, index, t_clean, planned, flight, options)
ok = false;
second = zeros(3, 1);
D = zeros(3);
shift = zeros(2, 1);
G = zeros(2, 3);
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
[periapsis, slope] = periapsis_radius(X(1:6), flight.mu(body));
if ~(periapsis > flight.radius(body) + 300)
    return
end
shift(1) = periapsis - flight.target_periapsis(1, index);
G(1, :) = slope * velocity_partials(X);
[~, Y, ~, ~, closest] = propagate_nbody(time, Y, time + lead, centre, options, 1e-12, 1e-6, 4 * (body == 5));
if body == 5
    [perigee, slope] = periapsis_radius(closest(1:6), flight.mu(4));
    if ~(perigee > flight.radius(4) + flight.minimum_perigee)
        return
    end
    shift(2) = perigee - flight.target_periapsis(2, index);
    G(2, :) = slope * velocity_partials(closest);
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

function P = velocity_partials(Y)
Phi = reshape(Y(7:42), 6, 6);
P = Phi(:, 4:6);
end

function Y = shift_centre(Y, t, a, b)
[ra, va] = ephemeris(t, a);
[rb, vb] = ephemeris(t, b);
Y(1:3) = Y(1:3) + ra - rb;
Y(4:6) = Y(4:6) + va - vb;
end
