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
