function tests = test_certified()
tests = functiontests(localfunctions);
end

function setupOnce(~)
setup_project();
load_kernels();
end

function test_interval_operations_contain_exact_values(t)
rng(4);
a = randn(500, 1);
b = randn(500, 1) + 3;
x = enclosure(a, a + rand(500, 1));
y = enclosure(b, b + rand(500, 1));
u = x.lo + rand(500, 1) .* width(x);
v = y.lo + rand(500, 1) .* width(y);
pairs = {x + y, u + v; x - y, u - v; x .* y, u .* v; x ./ (square(y) + 1), u ./ (v.^2 + 1); square(x), u.^2; atan(x), atan(u); sqrt(square(y)), abs(v)};
for k = 1:size(pairs, 1)
    verifyTrue(t, all(pairs{k, 1}.lo <= pairs{k, 2} & pairs{k, 1}.hi >= pairs{k, 2}));
end
end

function test_leg_enclosures_contain_point_solutions(t)
rng(9);
day = 86400;
mu = 132712440041.27942;
cases = {4, 3, '2024-08-15T00:00:00', '2025-09-01T00:00:00', 1, 2; 3, 4, '2025-09-01T00:00:00', '2026-10-01T00:00:00', 0, 0; 4, 4, '2026-10-01T00:00:00', '2029-01-20T00:00:00', 1, 2; 4, 7, '2029-01-20T00:00:00', '2031-08-01T00:00:00', 0, 0};
for k = 1:4
    n = 150;
    h = 0.3 * day;
    a = cspice_str2et(cases{k, 3}) + 40 * day * (rand(n, 1) - 0.5);
    b = cspice_str2et(cases{k, 4}) + 40 * day * (rand(n, 1) - 0.5);
    r = enclose_leg(cases{k, 1}, cases{k, 2}, enclosure(a, a + h), enclosure(b, b + h), cases{k, 5}, cases{k, 6});
    for i = 1:n
        x = a(i) + rand * h;
        y = b(i) + rand * h;
        [p1, w1] = body_from_sun(x, cases{k, 1});
        [p2, w2] = body_from_sun(y, cases{k, 2});
        [v1, v2, ok] = lambert_solve_mex(p1, p2, y - x, mu, cases{k, 5}, cases{k, 6});
        if ok
            verifyTrue(t, r.state(i) > 0);
            verifyTrue(t, norm(v1 - w1) >= r.out{4}.lo(i) && norm(v1 - w1) <= r.out{4}.hi(i));
            verifyTrue(t, norm(v2 - w2) >= r.in{4}.lo(i) && norm(v2 - w2) <= r.in{4}.hi(i));
        end
    end
end
end

function test_slices_cover_every_solution(t)
rng(12);
day = 86400;
mu = 132712440041.27942;
n = 300;
h = 0.02 * day;
a = cspice_str2et('2024-08-01T00:00:00') + 50 * day * (rand(n, 1) - 0.5);
b = cspice_str2et('2025-09-01T00:00:00') + 60 * day * (rand(n, 1) - 0.5);
for branch = 1:2
    pieces = cell(1, 12);
    for g = 1:12
        pieces{g} = enclose_leg(4, 3, enclosure(a, a + h), enclosure(b, b + h), 1, branch, [g 12]);
    end
    for i = 1:n
        x = a(i) + rand * h;
        y = b(i) + rand * h;
        [p1, w1] = body_from_sun(x, 4);
        [p2, w2] = body_from_sun(y, 3);
        [v1, v2, ok] = lambert_solve_mex(p1, p2, y - x, mu, 1, branch);
        if ok
            found = false;
            for g = 1:12
                r = pieces{g};
                found = found || (r.state(i) > 0 && norm(v1 - w1) >= r.out{4}.lo(i) && norm(v1 - w1) <= r.out{4}.hi(i) && norm(v2 - w2) >= r.in{4}.lo(i) && norm(v2 - w2) <= r.in{4}.hi(i));
            end
            verifyTrue(t, found);
        end
    end
end
end

function test_tilt_slices_cover_every_solution(t)
rng(3);
day = 86400;
mu = 132712440041.27942;
n = 300;
h = day / 64;
cases = {4, 7, '2028-12-31T21:00:00', '2032-01-05T09:00:00', 0, 0, 1, 1; 3, 4, '2025-09-01T00:00:00', '2026-10-01T00:00:00', 0, 0, 2, 30};
for c = 1:2
    a = cspice_str2et(cases{c, 3}) + cases{c, 8} * day * (rand(n, 1) - 0.5);
    b = cspice_str2et(cases{c, 4}) + cases{c, 8} * day * (rand(n, 1) - 0.5);
    r = enclose_leg(cases{c, 1}, cases{c, 2}, enclosure(a, a + h), enclosure(b, b + h), cases{c, 5}, cases{c, 6});
    whole = [r.state zeros(n, 16)];
    for g = 1:4
        whole(:, 2 * g:2 * g + 1) = [r.out{g}.lo r.out{g}.hi];
        whole(:, 8 + (2 * g:2 * g + 1)) = [r.in{g}.lo r.in{g}.hi];
    end
    [rows, owner] = tilt_rows(r.raw, whole, cases{c, 7}, 0.12, 256);
    if c == 1
        verifyGreaterThan(t, nnz(r.state == 4), 3);
    end
    for i = find(r.state == 1 | r.state == 4).'
        x = a(i) + rand * h;
        y = b(i) + rand * h;
        [p1, w1] = body_from_sun(x, cases{c, 1});
        [p2, w2] = body_from_sun(y, cases{c, 2});
        [v1, v2, ok] = lambert_solve_mex(p1, p2, y - x, mu, cases{c, 5}, cases{c, 6});
        if ok
            z = [v1 - w1; norm(v1 - w1); v2 - w2; norm(v2 - w2)].';
            mine = rows(owner == i, :);
            verifyTrue(t, any(all(mine(:, 2:2:16) <= z & mine(:, 3:2:17) >= z, 2)));
        end
    end
end
end

function test_bound_stays_below_the_best_solution(t)
p = certified_problem();
p.workers = 0;
guess = cspice_str2et({'2024-08-24T00:00:00', '2025-09-01T00:00:00', '2026-10-01T00:00:00', '2029-01-20T00:00:00', '2031-10-01T00:00:00'});
[dates, value] = best_ballistic(p, guess, [1 2; 0 0; 1 2; 0 0]);
p.first_step = 1 / 32;
h = p.first_step * p.day * p.scale;
p.start = p.start + (floor((dates - p.start) ./ h) - 1) .* h;
p.span_days = 3 * p.scale * p.first_step;
[~, c] = evalc('certify_optimum(p, value + 1e-6, 1 / 256)');
verifyLessThanOrEqual(t, max(c.history(:, 2)), value + 1e-9);
verifyGreaterThan(t, c.lower, value - 1e-3);
end

function [p, v] = body_from_sun(t, b)
[rs, vs] = ephemeris_mex(t, 1);
[rb, vb] = ephemeris_mex(t, b);
p = rb - rs;
v = vb - vs;
end
