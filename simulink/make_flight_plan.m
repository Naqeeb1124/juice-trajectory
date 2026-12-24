function flight = make_flight_plan()
root = fileparts(fileparts(mfilename('fullpath')));
S = load(fullfile(root, 'results', 'reference_fixed.mat'));
sol = S.sol;
E = load('ephemeris.mat', 'mu', 'radius');
day = 86400;
ev = sol.events;
flight.epoch = ev(1).t;
flight.step = 1200;
flight.force_options = S.options;
flight.mu = E.mu;
flight.radius = E.radius;
flight.initial_state = to_center(sol.states(:, 1), ev(1).t, 1, 4);
flight.initial_centre = 4;
flight.initial_mass = S.wet_mass;
flight.stop_time = 0;
is_target = strcmp({ev.type}, 'flyby') | strcmp({ev.type}, 'arrival');
k = find(is_target);
n = numel(k);
flight.target_body = zeros(1, n);
flight.target_time = zeros(1, n);
flight.target_bplane = zeros(3, n);
flight.target_periapsis = zeros(2, n);
for i = 1:n
    b = ev(k(i)).body;
    flight.target_body(i) = b;
    flight.target_time(i) = ev(k(i)).t;
    y = to_center(sol.states(:, k(i)), ev(k(i)).t, 1, b);
    flight.target_bplane(:, i) = bplane_target(y, E.mu(b));
    flight.target_periapsis(1, i) = periapsis_radius(y, E.mu(b));
    if b == 5
        y = to_center(sol.states(:, k(i)), ev(k(i)).t, 1, 4);
        [~, ~, ~, te, ye] = propagate_nbody_mex(ev(k(i)).t, y, ev(k(i)).t + 2 * day, 4, S.options, 1e-13, 1e-7, 4);
        flight.target_periapsis(2, i) = periapsis_radius(ye, E.mu(4));
        flight.perigee_time = te;
    end
end
flight.radial_limit = [8.1 19.0 16.1 21.7 Inf; 192.9 Inf Inf Inf Inf];
flight.aim_limit = [0.2 0.4 0.4 0.4 1; 0.4 1 1 1 1] .* flight.radial_limit;
flight.excess_weight = 0.05;
d = find(strcmp({ev.type}, 'dsm'));
flight.planned_time = ev(d(1)).t;
flight.planned_dv = sol.dv(:, d(1));
slots = zeros(0, 3);
slots(end + 1, :) = [ev(1).t + 25 * day, 1, 1];
slots(end + 1, :) = [ev(1).t + 35 * day, 1, 1];
slots(end + 1, :) = [flight.planned_time - sol.burns(1).duration / 2, 1, 2];
slots(end + 1, :) = [flight.planned_time + 14 * day, 1, 3];
for i = 1:n
    for lead = [28 14 7]
        slots(end + 1, :) = [flight.target_time(i) - lead * day, i, 4];
    end
    if i < n
        slots(end + 1, :) = [flight.target_time(i) + 7 * day + (i == 1) * day, i + 1, 5];
        slots(end + 1, :) = [flight.target_time(i) + 21 * day + (i == 1) * day, i + 1, 6];
    end
    if i == 1
        slots(end + 1, :) = [cspice_str2et('2025-01-01T00:00:00'), 2, 5];
    end
end
[~, order] = sort(slots(:, 1));
slots = slots(order, :);
grid = flight.epoch + round((slots(:, 1) - flight.epoch) / flight.step) * flight.step;
flight.slot_time = grid.';
flight.slot_target = slots(:, 2).';
flight.slot_kind = slots(:, 3).';
flight.decision_lead = 2 * day;
flight.minimum_dv = 5e-6;
flight.minimum_perigee = 4000;
flight.main_engine = [425 320];
flight.small_thrusters = [88 300];
flight.main_engine_threshold = 5e-3;
flight.range_noise = 5e-3;
flight.range_bias = 10e-3;
flight.rate_noise = 0.2e-6;
flight.points_per_day = 72;
flight.range_weight = sqrt(flight.range_noise^2 + flight.points_per_day * flight.range_bias^2);
flight.wheel_noise = 0.3e-6;
flight.process_noise = [flight.wheel_noise 1e-3];
flight.execution = [0.02 0.33 * pi / 180 2e-6 1e-4];
flight.injection_sigma = [0.1 1e-3];
flight.srp_sigma = 0.01;
flight.stop_time = ceil((flight.target_time(n) + 1 * day - flight.epoch) / flight.step) * flight.step;
flight.initial_estimate = [sol.states(:, 1); 1; 0; 0; 0];
sigma = [ones(1, 3), ones(1, 3) * 3e-3, 0.03, 1e-9 * ones(1, 3)];
flight.initial_root = diag(sigma);
flight.exclusion_after_target = 2 * day;
flight.campaign_before = 42 * day;
flight.campaign_after = 14 * day;
end
