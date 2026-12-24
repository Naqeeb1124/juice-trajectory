function tests = test_search()
tests = functiontests(localfunctions);
end

function setupOnce(~)
setup_project();
load_kernels();
end

function test_known_dates_give_one_route(t)
[~, out] = evalc('stage1_known_dates()');
verifyLessThan(t, out.ranked_mismatch(1), 0.2);
verifyGreaterThan(t, out.ranked_mismatch(2), 3);
verifyEqual(t, [out.flybys.altitude], [5131 8663 4834], 'RelTol', 0.01);
end

function test_next_leg_keeps_the_flyby_speed(t)
day = 86400;
t1 = cspice_str2et('2026-09-29T00:00:00');
mu = 132712440041.27942;
vin = [10.9; 0; 0];
[n, C] = match_next_leg_mex(4, 4, t1, vin, false, t1 + 700 * day, t1 + 900 * day, 6 * day, 3, 6678, 0);
verifyGreaterThan(t, n, 0);
[p1, v1] = body_from_sun(t1, 4);
for k = 1:n
    p2 = body_from_sun(C(1, k), 4);
    [v, ~, ok] = lambert_solve_mex(p1, p2, C(1, k) - t1, mu, C(2, k), C(3, k));
    verifyTrue(t, ok);
    verifyEqual(t, norm(v - v1), norm(vin), 'AbsTol', 1e-5);
end
end

function test_local_search_returns_feasible_optima(t)
dates = cspice_str2et({'2024-08-20T00:00:00', '2025-08-31T00:00:00', '2026-09-29T00:00:00', '2029-01-18T00:00:00', '2031-08-15T00:00:00'});
p = make_problem([dates 1 0 1 0 2 0 2 0], [4 3 4 4 7], [0; 0], [0; 0], 1, false, zeros(1, 4), false, design_constraints());
rng(3);
found = multistart_design(p, 4);
verifyNotEmpty(t, found);
for k = 1:numel(found)
    s = found{k};
    verifyLessThan(t, s.violation, 1e-5);
    verifyLessThan(t, max(abs(s.vinf_in(3:5) - s.vinf_out(3:5))), 1e-5);
    verifyGreaterThan(t, min(s.altitude(3:5)), 299);
    verifyGreaterThan(t, s.perihelion, 0.64 - 1e-5);
    verifyLessThan(t, norm(s.launch_vinf), 2.5 + 1e-5);
end
end

function [p, v] = body_from_sun(t, b)
[rs, vs] = ephemeris_mex(t, 1);
[rb, vb] = ephemeris_mex(t, b);
p = rb - rs;
v = vb - vs;
end
