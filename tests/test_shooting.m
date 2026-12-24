function tests = test_shooting()
tests = functiontests(localfunctions);
end

function setupOnce(t)
root = setup_project();
load_kernels();
S = load(fullfile(root, 'results', 'reference_fixed.mat'));
ev = events_from_solution(S.sol);
set = default_shooting_settings(ev);
set.options = S.options;
set.fix_launch = true;
set.min_altitude([ev.body] == 5) = 750;
set.max_altitude([ev.body] == 5) = 750;
t.TestData.impulsive = match_problem(ev, set);
set.finite_burns = true;
burn = find(strcmp({ev.type}, 'dsm'));
set.burn_rate(:, burn) = S.sol.burns(1).rate;
set.burn_mass(burn) = S.sol.burns(1).mass_before;
t.TestData.finite = match_problem(ev, set);
t.TestData.sol = S.sol;
end

function test_reference_is_continuous(t)
q = t.TestData.finite;
R = reshape(match_residuals(q.x0, q), 6, []);
verifyLessThan(t, max(vecnorm(R(1:3, :))), 0.1);
verifyLessThan(t, max(vecnorm(R(4:6, :))), 1e-7);
end

function test_exact_derivatives_match_differences(t)
q = t.TestData.impulsive;
x = q.x0;
[~, J] = match_residuals(x, q);
for e = 1:numel(q.ev)
    tolerance = 1e-6;
    if q.ev(e).body == 5
        tolerance = 1e-3;
    end
    for id = q.index{e}
        d = zeros(size(x));
        d(id) = 1e-3 * q.scale(id);
        difference = (match_residuals(x + d, q) - match_residuals(x - d, q)) / (2 * d(id));
        verifyLessThan(t, norm(difference - J(:, id)) / norm(J(:, id)), tolerance);
    end
end
end

function test_gaps_close_from_a_disturbed_start(t)
q = t.TestData.impulsive;
rng(6);
q.x0 = q.x0 + 1e-3 * q.scale .* randn(size(q.x0));
before = reshape(match_residuals(q.x0, q), 6, []);
[~, gap] = close_gaps(q, false);
verifyGreaterThan(t, max(vecnorm(before(1:3, :))), 100);
verifyLessThan(t, gap.position_gap, 0.06);
end

function test_primer_is_one_at_the_burn_and_nowhere_above(t)
q = t.TestData.impulsive;
[x, info] = optimize_match(q, close_gaps(q, false), 30);
sol = match_to_solution(x, q);
verifyEqual(t, 1e3 * info.dv, 1e3 * t.TestData.sol.total_dv, 'AbsTol', 0.02);
h = primer_history(sol, q, info, 0.2);
verifyEqual(t, h.dsm.magnitude, 1, 'AbsTol', 1e-5);
verifyLessThan(t, h.dsm.angle_deg, 1e-2);
verifyLessThan(t, abs(h.dsm.slope_per_day), 1e-6);
[~, peak] = evalc('primer_summary(sol, h)');
verifyLessThanOrEqual(t, peak, 1 + 1e-4);
end

function test_thrust_arc_equals_direct_integration(t)
sol = t.TestData.sol;
q = t.TestData.finite;
e = find(strcmp({sol.events.type}, 'dsm'));
y = sol.states(:, e);
dv = sol.dv(:, e);
engine = q.settings.engine;
engine.mass = 5956;
[after, burn] = burn_map(sol.events(e).t, y, dv, zeros(3, 1), engine, q.settings.options);
c = engine.isp * 9.80665e-3;
flow = engine.thrust / (c * 1e3);
u = dv / norm(dv);
o = q.settings.options;
[~, start] = propagate_nbody_mex(sol.events(e).t, y, burn.start, 1, o, 1e-13, 1e-7, 0);
f = @(s, z) [z(4:6); nbody_acceleration_mex(burn.start + s, z(1:3), z(4:6), 1, o, false) + engine.thrust * 1e-3 / (engine.mass - flow * s) * u];
[~, Z] = ode113(f, [0 burn.duration], start, odeset('RelTol', 1e-13, 'AbsTol', 1e-9));
[~, direct] = propagate_nbody_mex(burn.stop, Z(end, :).', sol.events(e).t, 1, o, 1e-13, 1e-7, 0);
verifyLessThan(t, norm(after(1:3) - direct(1:3)), 1e-3);
verifyLessThan(t, norm(after(4:6) - direct(4:6)), 1e-9);
verifyEqual(t, c * log(engine.mass / burn.final_mass), norm(dv), 'RelTol', 1e-12);
verifyLessThan(t, norm(after(4:6) - y(4:6) - dv), 1e-7);
end
