function [x, info] = optimize_match(q, x0, iterations)
E = load('ephemeris.mat', 'mu', 'radius');
set = q.settings;
ne = numel(q.ev);
nl = numel(q.legs);
S = q.scale;
w = repmat([1e-6; 1e-6; 1e-6; 5; 5; 5], nl, 1);
cache_z = [];
cache = [];
AU = 149597870.7;
trust = 60 * ones(ne, 1);
lb = -Inf(size(x0));
ub = Inf(size(x0));
for e = 1:ne
    id = q.index{e}(1);
    lb(id) = x0(id) - trust(e);
    ub(id) = x0(id) + trust(e);
    if set.fix_launch && e == 1
        lb(id) = x0(id);
        ub(id) = x0(id);
    end
    if isfield(set, 'epoch_window') && ~any(isnan(set.epoch_window(:, e)))
        lb(id) = (set.epoch_window(1, e) - q.t_ref(e)) / 86400;
        ub(id) = (set.epoch_window(2, e) - q.t_ref(e)) / 86400;
    end
end
o = optimoptions('fmincon', 'Algorithm', 'interior-point', 'HessianFcn', @hessian, 'InitBarrierParam', 1e-3, 'ScaleProblem', false, 'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
    'MaxIterations', iterations, 'MaxFunctionEvaluations', 5000, 'ConstraintTolerance', 1e-9, 'OptimalityTolerance', 1e-7, ...
    'StepTolerance', 1e-13, 'Display', set.display);
[z, f, flag, output, lambda] = fmincon(@objective, x0 ./ S, [], [], [], [], lb ./ S, ub ./ S, @constraints, o);
x = z .* S;
c = evaluate(z);
info.flag = flag;
info.reduced_curvature = reduced_curvature(z, lambda);
info.costate = reshape(-w .* lambda.eqnonlin(1:6 * nl), 6, []);
info.inequality_multipliers = lambda.ineqnonlin;
info.iterations = output.iterations;
info.cost = f;
info.optimality = output.firstorderopt;
R = reshape(c.res, 6, []);
info.position_gap = max(sqrt(sum(R(1:3, :).^2, 1)));
info.velocity_gap = max(sqrt(sum(R(4:6, :).^2, 1)));
[ci, ~] = constraints(z);
info.inequality = max(ci);
info.dv = 0;
for e = 1:ne
    if strcmp(q.ev(e).type, 'dsm')
        info.dv = info.dv + norm(x(q.index{e}(2:4)));
    end
end
info.arrival_vinf = norm(x(q.index{ne}(2:4)));

    function c = evaluate(z)
        if isempty(cache_z) || ~isequal(z, cache_z)
            try
                [cache.res, cache.J, cache.aux] = match_residuals(z .* S, q);
            catch
                cache.res = 1e9 * ones(6 * nl, 1);
                cache.J = zeros(6 * nl, numel(z));
                cache.aux.mid = 1e8 * ones(6, nl);
                cache.aux.mid_jacobian = repmat({zeros(6, numel(z))}, 1, nl);
            end
            cache_z = z;
        end
        c = cache;
    end

    function [f, g] = objective(z)
        x = z .* S;
        f = 0;
        g = zeros(size(x));
        for e = 1:ne
            id = q.index{e}(2:4);
            if strcmp(q.ev(e).type, 'dsm')
                d = x(id);
                s = sqrt(dot(d, d) + set.smoothing^2);
                f = f + s;
                g(id) = d / s;
            elseif strcmp(q.ev(e).type, 'arrival')
                v = x(id);
                s = sqrt(dot(v, v) + 2 * E.mu(7) / (set.jupiter_periapsis * 71492));
                f = f + set.joi_weight * s;
                g(id) = set.joi_weight * v / s;
            end
        end
        g = g .* S;
    end

    function H = hessian(z, lambda)
        x = z .* S;
        n = numel(x);
        H = zeros(n);
        c = evaluate(z);
        lm = w .* lambda.eqnonlin(1:6 * nl);
        fixed_count = 0;
        [~, ~, ~, ~, groups] = constraints(z);
        li = lambda.ineqnonlin;
        hx = 1e-4 * S;
        for e = 1:ne
            legs = legs_of_event(e);
            for i = q.index{e}
                xp = x;
                xp(i) = xp(i) + hx(i);
                xm = x;
                xm(i) = xm(i) - hx(i);
                [~, Jp, ap] = match_residuals(xp, q, legs);
                [~, Jm, am] = match_residuals(xm, q, legs);
                d = zeros(n, 1);
                for k = legs
                    rows = 6 * (k - 1) + (1:6);
                    d = d + (Jp(rows, :) - Jm(rows, :)).' * lm(rows);
                    lp = li(groups.perihelion(k));
                    if lp > 0 && c.aux.mid(1, k) ~= 0
                        fun = @(y) set.perihelion_min - osculating_perihelion(y) / AU;
                        d = d + lp * (ap.mid_jacobian{k}.' * numeric_gradient(fun, ap.mid(:, k)) - am.mid_jacobian{k}.' * numeric_gradient(fun, am.mid(:, k)));
                    end
                end
                H(:, i) = H(:, i) + d / (2 * hx(i));
            end
        end
        for e = 1:ne
            id = q.index{e}(2:end);
            p = x(id);
            kind = q.ev(e).type;
            switch kind
                case 'dsm'
                    s = sqrt(dot(p, p) + set.smoothing^2);
                    H(id, id) = H(id, id) + eye(3) / s - p * p.' / s^3;
                case 'arrival'
                    s = sqrt(dot(p, p) + 2 * E.mu(7) / (set.jupiter_periapsis * 71492));
                    H(id, id) = H(id, id) + set.joi_weight * (eye(3) / s - p * p.' / s^3);
                case 'launch'
                    fun = @(p) launch_constraints(p, set, sun_direction(q, x)).' * li(groups.event{e});
                    H(id, id) = H(id, id) + numeric_hessian(fun, p);
                case 'flyby'
                    b = q.ev(e).body;
                    fun = @(p) flyby_constraints(p, q.fixed_dir(:, e), E.mu(b), E.radius(b), set.min_altitude(e), set.max_altitude(e)).' * li(groups.event{e});
                    H(id, id) = H(id, id) + numeric_hessian(fun, p);
                    if set.min_altitude(e) == set.max_altitude(e)
                        fixed_count = fixed_count + 1;
                        l = lambda.eqnonlin(6 * nl + fixed_count);
                        H(id, id) = H(id, id) + l * numeric_hessian(@(p) altitude_equality(p, q.fixed_dir(:, e), E.mu(b), E.radius(b), set.min_altitude(e)), p);
                    end
            end
        end
        H = 0.5 * (H + H.') .* (S * S.');
    end

    function r = reduced_curvature(z, lambda)
        H = hessian(z, lambda);
        [ci, ~, gi, ge] = constraints(z);
        A = [ge gi(:, ci > -1e-6 & lambda.ineqnonlin > 1e-7)];
        fixed = lb == ub;
        A = [A double((1:numel(z)).' == find(fixed).')];
        Z = null(A.', 1e-9);
        [V, D] = eig(0.5 * (Z.' * H * Z + (Z.' * H * Z).'));
        [values, order] = sort(diag(D));
        r.values = values;
        r.direction = Z * V(:, order(1)) .* S;
    end

    function legs = legs_of_event(e)
        legs = [];
        for k = 1:nl
            if any(q.legs{k}.chain == e) || q.legs{k}.target == e
                legs(end + 1) = k;
            end
        end
    end

    function [ci, ce, gi, ge, groups] = constraints(z)
        c = evaluate(z);
        x = z .* S;
        ce = w .* c.res;
        ge = ((w .* c.J) .* S.').';
        ci = zeros(0, 1);
        Gi = zeros(numel(x), 0);
        groups.event = cell(1, ne);
        groups.perihelion = zeros(1, nl);
        for e = 1:ne
            before = numel(ci);
            id = q.index{e};
            p = x(id(2:end));
            if strcmp(q.ev(e).type, 'launch')
                [ci, Gi] = append(ci, Gi, id, p, @(p) launch_constraints(p, set, sun_direction(q, x)));
            elseif strcmp(q.ev(e).type, 'flyby')
                b = q.ev(e).body;
                [ci, Gi] = append(ci, Gi, id, p, @(p) flyby_constraints(p, q.fixed_dir(:, e), E.mu(b), E.radius(b), ...
                    set.min_altitude(e), set.max_altitude(e)));
                if set.min_altitude(e) == set.max_altitude(e)
                    fun = @(p) altitude_equality(p, q.fixed_dir(:, e), E.mu(b), E.radius(b), set.min_altitude(e));
                    ce(end + 1, 1) = fun(p);
                    row = zeros(numel(x), 1);
                    for i = 1:numel(p)
                        d = zeros(numel(p), 1);
                        d(i) = 1e-6;
                        row(id(i + 1)) = (fun(p + d) - fun(p - d)) / 2e-6;
                    end
                    ge(:, end + 1) = row .* S;
                end
            end
            groups.event{e} = before + 1:numel(ci);
        end
        for k = 1:nl
            y = c.aux.mid(:, k);
            fun = @(y) set.perihelion_min - osculating_perihelion(y) / AU;
            v = fun(y);
            if v > -0.15
                gy = numeric_gradient(fun, y);
                ci(end + 1, 1) = v;
                Gi(:, end + 1) = c.aux.mid_jacobian{k}.' * gy;
            else
                ci(end + 1, 1) = -0.15;
                Gi(:, end + 1) = 0;
            end
            groups.perihelion(k) = numel(ci);
        end
        gi = Gi .* S;
    end
end

function [ci, Gi] = append(ci, Gi, id, p, fun)
v = fun(p);
m = numel(p);
G = zeros(numel(v), m);
for k = 1:m
    d = zeros(m, 1);
    d(k) = 1e-6;
    G(:, k) = (fun(p + d) - fun(p - d)) / 2e-6;
end
n0 = numel(ci);
ci = [ci; v];
Gi(id(2:end), n0 + (1:numel(v))) = G.';
if size(Gi, 2) < numel(ci)
    Gi(:, numel(ci)) = 0;
end
end

function u = sun_direction(q, x)
t = q.t_ref(1) + x(q.index{1}(1)) * 86400;
u = ephemeris_mex(t, 4) - ephemeris_mex(t, 1);
u = u / norm(u);
end

function c = launch_constraints(p, set, outward)
pole = [0; 0.397777155931914; 0.917482062069182];
s = dot(pole, p) / norm(p);
c = [norm(p) - set.launch_vinf_max; s - sind(set.declination(2)); sind(set.declination(1)) - s; (2 * set.night - 1) * dot(p, outward)];
end

function c = flyby_constraints(p, direction, mu, radius, lowest, highest)
y = event_state('flyby', [p; direction], 0, struct('mu', mu));
rp = norm(y(1:3));
if lowest == highest
    c = [-1; -1];
else
    c = [log((radius + lowest) / rp); log(rp / (radius + highest))];
end
end

function c = altitude_equality(p, direction, mu, radius, target)
y = event_state('flyby', [p; direction], 0, struct('mu', mu));
c = log(norm(y(1:3)) / (radius + target));
end

function q = osculating_perihelion(y)
mu = 132712440041.27942;
h = cross(y(1:3), y(4:6));
e = cross(y(4:6), h) / mu - y(1:3) / norm(y(1:3));
q = dot(h, h) / mu / (1 + norm(e));
end

function g = numeric_gradient(fun, y)
h = [100; 100; 100; 1e-5; 1e-5; 1e-5];
g = zeros(6, 1);
for i = 1:6
    d = zeros(6, 1);
    d(i) = h(i);
    g(i) = (fun(y + d) - fun(y - d)) / (2 * h(i));
end
end

function H = numeric_hessian(fun, p)
m = numel(p);
h = 1e-3;
H = zeros(m);
for i = 1:m
    for j = i:m
        a = zeros(m, 1);
        b = a;
        a(i) = h;
        b(j) = h;
        H(i, j) = (fun(p + a + b) - fun(p + a - b) - fun(p - a + b) + fun(p - a - b)) / (4 * h^2);
        H(j, i) = H(i, j);
    end
end
end
