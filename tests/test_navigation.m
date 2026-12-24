function tests = test_navigation()
tests = functiontests(localfunctions);
end

function setupOnce(t)
setup_project();
load_kernels();
t.TestData.flight = make_flight_plan();
end

function test_root_update_equals_the_kalman_update(t)
rng(8);
S = tril(randn(10));
P = S * S.';
h = randn(1, 10);
sigma = 0.3;
x = randn(10, 1);
z = 0.4;
[y, R] = filter_update(x, S, z, 0.1, h, sigma);
K = P * h.' / (h * P * h.' + sigma^2);
verifyEqual(t, y, x + K * 0.3, 'AbsTol', 1e-11);
verifyEqual(t, R * R.', P - K * h * P, 'AbsTol', 1e-10);
end

function test_burn_centroid_matches_the_integral(t)
flight = t.TestData.flight;
c = 320 * 9.80665e-3;
flow = 425 / (c * 1e3);
mass = 5956;
dv = 0.2182;
duration = burn_duration(dv, mass, flight);
s = linspace(0, duration, 200001);
a = 425e-3 ./ (mass - flow * s);
expected = trapz(s, a .* s) / trapz(s, a);
verifyEqual(t, burn_centroid(dv, duration, flight), expected, 'RelTol', 1e-6);
end

function test_guidance_returns_the_planned_burn(t)
flight = t.TestData.flight;
o = flight.force_options;
epoch = flight.epoch;
[~, y] = propagate_nbody_mex(epoch, flight.initial_state, epoch + 5 * 86400, 4, o, 1e-13, 1e-7, 0);
y = to_center(y, epoch + 5 * 86400, 4, 1);
start = flight.slot_time(3) - 2 * 86400;
[~, y] = propagate_nbody_mex(epoch + 5 * 86400, y, start, 1, o, 1e-13, 1e-7, 0);
[dv, ~, ~, ok] = guidance_step_mex(3, [y; 1; 0; 0; 0], start, 5956, flight);
verifyTrue(t, ok);
verifyEqual(t, norm(dv), norm(flight.planned_dv), 'AbsTol', 5e-6);
end

function test_bplane_components(t)
mu = 324858.592;
vin = [6; 3; -1];
y = periapsis_state(vin, rotate_vinf(vin, mu, 11000, 1.1), 11000, mu);
b = bplane_target(y, mu);
s2 = dot(vin, vin);
verifyEqual(t, norm(b(1:2)), 11000 * sqrt(1 + 2 * mu / (11000 * s2)), 'RelTol', 1e-10);
verifyEqual(t, b(3), 0, 'AbsTol', 1e-6);
end

function test_late_guidance_keeps_a_shifted_aim_point(t)
flight = t.TestData.flight;
o = flight.force_options;
S = load(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results', 'reference_fixed.mat'));
ev = S.sol.events;
m = find([ev.body] == 5, 1);
y = to_center(S.sol.states(:, m), ev(m).t, 1, 5);
[~, y] = propagate_nbody_mex(ev(m).t, y, ev(m).t - 0.7 * 86400, 5, o, 1e-13, 1e-8, 0);
y = to_center(y, ev(m).t - 0.7 * 86400, 5, 1);
start = flight.slot_time(7) - 2 * 86400;
[~, y] = propagate_nbody_mex(ev(m).t - 0.7 * 86400, y, start, 1, o, 1e-13, 1e-8, 0);
[~, ve] = ephemeris_mex(start, 4);
[~, vs] = ephemeris_mex(start, 1);
delay = 3000;
y(1:3) = y(1:3) - delay * (y(4:6) - (ve - vs));
[dv, ~, miss, ok] = guidance_step_mex(7, [y; 1; 0; 0; 0], start, 5500, flight);
verifyTrue(t, ok);
verifyLessThan(t, norm(dv), 0.02);
verifyTrue(t, all(isfinite(miss)));
end
