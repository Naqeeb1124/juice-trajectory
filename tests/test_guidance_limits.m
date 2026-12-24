function tests = test_guidance_limits()
tests = functiontests(localfunctions);
end

function setupOnce(t)
setup_project();
load_kernels();
t.TestData.flight = make_flight_plan();
end

function test_periapsis_slope(t)
mu = 398600.4;
y = [9000; -4000; 2000; 3; 9; -2];
[~, slope] = periapsis_radius(y, mu);
numeric = zeros(1, 6);
for k = 1:6
    h = 1e-2 * (k <= 3) + 1e-5 * (k > 3);
    d = zeros(6, 1);
    d(k) = h;
    numeric(k) = (periapsis_radius(y + d, mu) - periapsis_radius(y - d, mu)) / (2 * h);
end
verifyEqual(t, slope, numeric, 'RelTol', 1e-6);
end

function test_bounded_step_equals_quadratic_programming(t)
rng(2);
o = optimoptions('quadprog', 'Display', 'off', 'OptimalityTolerance', 1e-12, 'ConstraintTolerance', 1e-12);
for k = 1:60
    A = randn(6, 3);
    b = randn(6, 1);
    G = randn(2, 3);
    shift = randn(2, 1);
    limit = abs(randn(2, 1)) / 2;
    expected = quadprog(A.' * A, A.' * b, [G; -G], [limit - shift; limit + shift], [], [], [], [], [], o);
    verifyEqual(t, bounded_step(A, b, G, shift, limit), expected, 'AbsTol', 1e-7);
end
end

function test_reference_flight_has_no_offset(t)
flight = t.TestData.flight;
planned = [flight.target_periapsis(1, 1); flight.target_periapsis(2, 1); flight.target_periapsis(1, 2:4).'];
size_body = reshape(flight.radius([5 4 3 4 4]), [], 1);
near = struct('altitude', num2cell((planned - size_body).'));
g = delivery_gate({near, near}, flight);
verifyTrue(t, all([g.passed]));
verifyLessThan(t, max([g.spread]), 1e-6);
near(3).altitude = near(3).altitude + 2 * flight.radial_limit(1, 2);
g = delivery_gate({near, near}, flight);
verifyEqual(t, [g.passed], logical([1 1 0 1 1]));
end

function test_lost_flight_fails_the_gate(t)
flight = t.TestData.flight;
planned = [flight.target_periapsis(1, 1); flight.target_periapsis(2, 1); flight.target_periapsis(1, 2:4).'];
size_body = reshape(flight.radius([5 4 3 4 4]), [], 1);
near = struct('altitude', num2cell((planned - size_body).'));
all_flights = repmat({near}, 1, 120);
g = delivery_gate(all_flights, flight);
verifyTrue(t, all([g.passed]));
all_flights{61}(4).altitude = -6377;
all_flights{61}(5).altitude = NaN;
g = delivery_gate(all_flights, flight);
verifyEqual(t, [g.passed], logical([1 1 1 0 0]));
end

function test_guidance_recovers_from_an_impact_course(t)
flight = t.TestData.flight;
o = flight.force_options;
S = load(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results', 'reference_fixed.mat'));
ev = S.sol.events;
slots = [5 11 15 20];
for s = slots
    index = flight.slot_target(s);
    body = flight.target_body(index);
    start = flight.slot_time(s);
    entry = flight.target_time(index) - 86400 * (1 - 0.9 * (body == 5));
    m = find([ev.t] < start, 1, 'last');
    y = S.sol.states(:, m);
    y(4:6) = y(4:6) + S.sol.dv(:, m);
    [~, y] = propagate_nbody_mex(ev(m).t, y, start, 1, o, 1e-13, 1e-8, 0);
    for fraction = [0.002 0.2 0.7]
        dv = aim_inside(start, y, entry, body, fraction, flight);
        z = y;
        z(4:6) = z(4:6) + dv;
        [~, ~, ~, ok] = guidance_step_mex(s, [z; 1; 0; 0; 0], start, 5450, flight);
        verifyTrue(t, ok, sprintf('slot %d fraction %.3f', s, fraction));
    end
end
end

function dv = aim_inside(start, y, entry, body, fraction, flight)
mu = flight.mu(body);
radius = flight.radius(body);
dv = zeros(3, 1);
for it = 1:10
    [b, x] = aim_point(start, y, dv, entry, body, flight);
    speed2 = dot(x(4:6), x(4:6)) - 2 * mu / norm(x(1:3));
    impact = radius * sqrt(1 + 2 * mu / (radius * speed2));
    e = b - fraction * impact * [cosd(82); sind(82)];
    if norm(e) < 1
        return
    end
    J = zeros(2, 3);
    for k = 1:3
        d = zeros(3, 1);
        d(k) = 1e-5;
        J(:, k) = (aim_point(start, y, dv + d, entry, body, flight) - b) / 1e-5;
    end
    dv = dv - pinv(J) * e;
end
error('test:aim', 'no impact course found');
end

function [b, x] = aim_point(start, y, dv, entry, body, flight)
y(4:6) = y(4:6) + dv;
[~, z] = propagate_nbody_mex(start, y, entry, 1, flight.force_options, 1e-12, 1e-6, 0);
x = to_center(z(1:6), entry, 1, body);
b = bplane_target(x, flight.mu(body));
b = b(1:2);
end

function test_guidance_keeps_the_aim_inside_the_limits(t)
flight = t.TestData.flight;
o = flight.force_options;
S = load(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results', 'reference_fixed.mat'));
ev = S.sol.events;
m = find([ev.body] == 5, 1);
y = to_center(S.sol.states(:, m), ev(m).t, 1, 5);
[~, y] = propagate_nbody_mex(ev(m).t, y, ev(m).t - 0.7 * 86400, 5, o, 1e-13, 1e-8, 0);
y = to_center(y, ev(m).t - 0.7 * 86400, 5, 1);
start = flight.slot_time(6);
[~, y] = propagate_nbody_mex(ev(m).t - 0.7 * 86400, y, start, 1, o, 1e-13, 1e-8, 0);
y(4:6) = y(4:6) + [2; -1; 1] * 1e-3;
[dv, duration, ~, ok] = guidance_step_mex(6, [y; 1; 0; 0; 0], start, 5500, flight);
verifyTrue(t, ok);
centre = start + burn_centroid(norm(dv), duration, flight);
[~, z] = propagate_nbody_mex(start, y, centre, 1, o, 1e-13, 1e-8, 0);
z(4:6) = z(4:6) + dv;
entry = ev(m).t - 0.7 * 86400;
[~, z] = propagate_nbody_mex(centre, z, entry, 1, o, 1e-13, 1e-8, 0);
[~, ~, ~, ~, moon] = propagate_nbody_mex(entry, to_center(z, entry, 1, 5), ev(m).t + 0.2 * 86400, 5, o, 1e-13, 1e-8, 5);
[~, ~, ~, ~, earth] = propagate_nbody_mex(entry, to_center(z, entry, 1, 4), ev(m).t + 2 * 86400, 4, o, 1e-13, 1e-8, 4);
offset = [norm(moon(1:3)); norm(earth(1:3))] - flight.target_periapsis(:, 1);
verifyLessThan(t, abs(offset), flight.aim_limit(:, 1) + [0.5; 5]);
end
