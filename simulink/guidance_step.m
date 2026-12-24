function [dv, duration, miss, converged] = guidance_step(slot, x, tx, mass, flight)
dv = zeros(3, 1);
duration = 0;
miss = zeros(3, 1);
converged = false;
start = flight.slot_time(slot);
kind = flight.slot_kind(slot);
index = flight.slot_target(slot);
o = flight.force_options;
o(1) = o(1) * x(7);
target_body = flight.target_body(index);
target_time = flight.target_time(index);
target_bplane = flight.target_bplane(:, index);
y = x(1:6);
if start > tx
    [~, y] = propagate_nbody(tx, x(1:6), start, 1, o, 1e-12, 1e-6, 0);
end
guess = zeros(3, 1);
if kind == 2
    guess = flight.planned_dv;
end
planned = start < flight.planned_time - 86400;
time_after_next = 3600;
if slot < numel(flight.slot_time) && flight.slot_target(slot + 1) == index
    time_after_next = target_time - flight.slot_time(slot + 1);
end
reference_dv = guess;
for pass = 1:2
    duration = burn_duration(norm(guess), mass, flight);
    centre = start + burn_centroid(norm(guess), duration, flight);
    yc = y;
    if centre > start
        [~, yc] = propagate_nbody(start, y, centre, 1, o, 1e-12, 1e-6, 0);
    end
    [dv, miss, converged] = compute_correction(centre, yc, reference_dv, target_body, target_time, target_bplane, planned, time_after_next, flight, o);
    guess = dv;
    if norm(dv) < flight.main_engine_threshold
        break
    end
end
duration = burn_duration(norm(dv), mass, flight);
if ~converged || norm(dv) < flight.minimum_dv
    if ~converged
        converged = false;
    end
    dv = zeros(3, 1);
    duration = 0;
end
end
