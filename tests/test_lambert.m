function tests = test_lambert()
tests = functiontests(localfunctions);
end

function setupOnce(~)
setup_project();
end

function test_round_trip_all_branches(t)
rng(7);
mu = 1.32712440041279419e11;
au = 149597870.7;
worst = 0;
solved = 0;
for k = 1:400
    r1 = au * (0.5 + 1.5 * rand) * unit([randn(2, 1); 0.1 * randn]);
    r2 = au * (0.5 + 5 * rand) * unit([randn(2, 1); 0.1 * randn]);
    tof = 86400 * (60 + 1500 * rand);
    list = lambert_all(r1, r2, tof, mu, 3);
    for j = 1:numel(list)
        [r, v] = kepler_propagate(r1, list(j).v1, tof, mu);
        worst = max([worst, norm(r - r2) / norm(r2), norm(v - list(j).v2) / norm(v)]);
        solved = solved + 1;
        h = cross(r1, list(j).v1);
        verifyGreaterThan(t, h(3), 0);
    end
end
fprintf('lambert solutions %d worst relative residual %.3e\n', solved, worst);
verifyGreaterThan(t, solved, 700);
verifyLessThan(t, worst, 1e-9);
end

function test_time_derivatives(t)
for lambda = [-0.8 -0.2 0.3 0.9]
    for N = 0:2
        for x = [-0.7 -0.1 0.4 0.8]
            h = 1e-5;
            [~, d1, d2] = lambert_time(x, lambda, N);
            Tp = lambert_time(x + h, lambda, N);
            Tm = lambert_time(x - h, lambda, N);
            [~, dp] = lambert_time(x + h, lambda, N);
            [~, dm] = lambert_time(x - h, lambda, N);
            verifyEqual(t, d1, (Tp - Tm) / (2 * h), 'RelTol', 1e-5, 'AbsTol', 1e-6);
            verifyEqual(t, d2, (dp - dm) / (2 * h), 'RelTol', 1e-5, 'AbsTol', 1e-5);
        end
    end
end
end

function test_branches_are_distinct_and_ordered(t)
mu = 1.32712440041279419e11;
au = 149597870.7;
r1 = [au; 0; 0];
r2 = [0; 1.1 * au; 0.02 * au];
tof = 700 * 86400;
[~, ~, ok1, i1] = lambert_solve(r1, r2, tof, mu, 1, 1);
[~, ~, ok2, i2] = lambert_solve(r1, r2, tof, mu, 1, 2);
verifyTrue(t, ok1 && ok2);
verifyLessThan(t, i1.x, i2.x);
end

function test_antiparallel_positions_need_a_plane(t)
mu = 1.32712440041279419e11;
au = 149597870.7;
r1 = [au; 0; 0];
r2 = [-1.2 * au; 0; 0];
tof = 250 * 86400;
[~, ~, ok, info] = lambert_solve(r1, r2, tof, mu, 0, 0);
verifyFalse(t, ok);
verifyTrue(t, info.singular);
[v1, ~, ok] = lambert_solve(r1, r2, tof, mu, 0, 0, [0; 0; 1]);
verifyTrue(t, ok);
r = kepler_propagate(r1, v1, tof, mu);
verifyEqual(t, r, r2, 'AbsTol', 1);
end

function u = unit(x)
u = x / norm(x);
end
