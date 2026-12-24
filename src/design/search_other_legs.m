function rows = search_other_legs(leaders, starts)
root = setup_project();
load_kernels();
D = load(fullfile(root, 'build', 'design_joi_main.mat'));
chosen = distinct_optima(D.optima, leaders);
tasks = {};
for k = 1:numel(chosen)
    s = chosen{k};
    for leg = 2:numel(s.p.sequence) - 1
        tasks{end + 1} = {k, leg};
    end
end
fprintf('%d designs, %d tasks with one manoeuvre on a later leg\n', numel(chosen), numel(tasks));
start_pool();
parfevalOnAll(@load_kernels, 0);
rows = zeros(numel(tasks), 6);
parfor i = 1:numel(tasks)
    a = tasks{i};
    rows(i, :) = best_with_manoeuvre(chosen{a{1}}, a{1}, a{2}, starts, 2000 + i);
end
for k = 1:numel(chosen)
    s = chosen{k};
    fprintf('design %d launch %s cost %.2f m/s without a manoeuvre on later legs\n', k, cspice_et2utc(s.q.epochs(1), 'C', 0), 1e3 * s.objective);
    for r = rows(rows(:, 1) == k, :).'
        fprintf('  leg %d: best cost change %+8.3f m/s, burn %8.3f m/s, converged starts %d of %d\n', r(2), r(3), r(4), r(5), r(6));
    end
end
save(fullfile(root, 'build', 'other_legs.mat'), 'rows');
if nargout == 0
    clear rows
end
end

function chosen = distinct_optima(optima, count)
chosen = {};
for k = 1:numel(optima)
    s = optima{k};
    near = cellfun(@(c) abs(c.q.epochs(1) - s.q.epochs(1)) < 5 * 86400 && c.p.lega == s.p.lega, chosen);
    if ~any(near) && s.p.dsm_count(1) == 1
        chosen{end + 1} = s;
    end
    if numel(chosen) == count
        break
    end
end
end

function row = best_with_manoeuvre(s, index, leg, starts, seed)
rng(seed);
mu = 132712440041.27942;
AU = 149597870.7;
p = s.p;
N = p.revs(1, leg);
b = p.branch(1, leg);
p.dsm_count(leg) = 1;
nb = numel(p.sequence);
m1 = p.dsm_count(1);
head = nb + 4 * m1;
[r0, ~] = heliocentric(s.q.epochs(leg), p.sequence(leg));
r1 = heliocentric(s.q.epochs(leg + 1), p.sequence(leg + 1));
span = s.q.epochs(leg + 1) - s.q.epochs(leg);
v0 = lambert_solve_mex(r0, r1, span, mu, N, b);
day = 86400;
t = (s.q.epochs - p.t_ref).' / day;
window = 20 * ones(nb, 1);
window(nb) = 200;
lb = [t - window; -Inf(4 * m1, 1); 0.05; -6 * ones(3, 1); -Inf(3 * p.lega, 1)];
ub = [t + window; Inf(4 * m1, 1); 0.95; 6 * ones(3, 1); Inf(3 * p.lega, 1)];
lb(nb + (1:m1)) = 0.05;
ub(nb + (1:m1)) = 0.95;
ub(nb) = min(ub(nb), (p.latest_arrival - p.t_ref) / day);
if p.lega
    lb(end - 2:end) = [0.3; (1737.4 + p.moon_altitude_min) / 1000; -2 * pi];
    ub(end - 2:end) = [3; 30; 2 * pi];
end
o = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', 'MaxIterations', 200, 'MaxFunctionEvaluations', 4e4, 'StepTolerance', 1e-10, ...
    'ConstraintTolerance', 1e-6, 'OptimalityTolerance', 1e-6, 'FiniteDifferenceType', 'central', 'FiniteDifferenceStepSize', 1e-6);
warning('off', 'all');
best = Inf;
burn = NaN;
feasible = 0;
for k = 1:starts
    f = 0.06 + 0.88 * (k - rand) / starts;
    [r, v] = kepler_propagate(r0, v0, f * span, mu);
    [p.revs(1, leg), p.branch(1, leg), first] = arc_label(r0, v0, r, f * span, mu);
    [p.revs(2, leg), p.branch(2, leg), second] = arc_label(r, v, r1, (1 - f) * span, mu);
    if ~first || ~second
        continue
    end
    m = mga_functions(p);
    size_offset = 10^(-5 + 3 * mod(k, 4) / 3);
    offset = size_offset * randn(3, 1) .* [1; 1; 0.2];
    z = [s.z(1:head); f; r / AU + offset; s.z(head + 1:end)];
    try
        [x, value, flag] = fmincon(m.objective, min(max(z, lb), ub), [], [], [], [], lb, ub, m.constraints, o);
        [c, ceq] = m.constraints(x);
    catch
        continue
    end
    if flag > 0 && max([c(:); abs(ceq(:))]) < 1e-5
        feasible = feasible + 1;
        if value < best
            best = value;
            q = mga_solution(x, p);
            burn = 1e3 * q.dv_norm(1, leg);
        end
    end
end
row = [index leg 1e3 * (best - s.objective) burn feasible starts];
end

function [r, v] = heliocentric(t, body)
[rs, vs] = ephemeris_mex(t, 1);
[r, v] = ephemeris_mex(t, body);
r = r - rs;
v = v - vs;
end

function [N, branch, found] = arc_label(r0, v0, r1, span, mu)
found = false;
N = 0;
branch = 0;
best = 1e-6;
for n = 0:4
    for b = (n > 0):2 * (n > 0)
        [v, ~, ok] = lambert_solve_mex(r0, r1, span, mu, n, b);
        if ok && norm(v - v0) < best
            best = norm(v - v0);
            N = n;
            branch = b;
            found = true;
        end
    end
end
end
