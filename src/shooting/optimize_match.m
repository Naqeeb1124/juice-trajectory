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
o = optimoptions('fmincon', 'Algorithm', 'sqp', 'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
    'MaxIterations', iterations, 'MaxFunctionEvaluations', 5000, 'ConstraintTolerance', 1e-9, 'OptimalityTolerance', 1e-7, ...
    'StepTolerance', 1e-13, 'Display', set.display);
[z, f, flag, output] = fmincon(@objective, x0 ./ S, [], [], [], [], lb ./ S, ub ./ S, @constraints, o);
x = z .* S;
c = evaluate(z);
info.flag = flag;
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

    function [ci, ce, gi, ge] = constraints(z)
        c = evaluate(z);
        x = z .* S;
        ce = w .* c.res;
        ge = ((w .* c.J) .* S.').';
        ci = zeros(0, 1);
        Gi = zeros(numel(x), 0);
        for e = 1:ne
            id = q.index{e};
            p = x(id(2:end));
            if strcmp(q.ev(e).type, 'launch')
                [ci, Gi] = append(ci, Gi, id, p, @(p) launch_constraints(p, set));
            elseif strcmp(q.ev(e).type, 'flyby')
                b = q.ev(e).body;
                [ci, Gi] = append(ci, Gi, id, p, @(p) flyby_constraints(p, q.fixed_dir(:, e), E.mu(b), E.radius(b), ...
                    set.min_altitude(e), set.max_altitude(e)));
            end
        end
        for k = 1:nl
            y = c.aux.mid(:, k);
            fun = @(y) set.perihelion_min - osculating_perihelion(y) / AU;
            v = fun(y);
            if v > -0.15
                h = [1; 1; 1; 1e-7; 1e-7; 1e-7] * 10;
                gy = zeros(6, 1);
                for i = 1:6
                    d = zeros(6, 1);
                    d(i) = h(i);
                    gy(i) = (fun(y + d) - fun(y - d)) / (2 * h(i));
                end
                ci(end + 1, 1) = v;
                Gi(:, end + 1) = c.aux.mid_jacobian{k}.' * gy;
            else
                ci(end + 1, 1) = -0.15;
                Gi(:, end + 1) = 0;
            end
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

function c = launch_constraints(p, set)
pole = [0; 0.397777155931914; 0.917482062069182];
s = dot(pole, p) / norm(p);
c = [norm(p) - set.launch_vinf_max; s - sind(set.declination(2)); sind(set.declination(1)) - s];
end

function c = flyby_constraints(p, direction, mu, radius, lowest, highest)
y = event_state('flyby', [p; direction], 0, struct('mu', mu));
rp = norm(y(1:3));
c = [log((radius + lowest) / rp); log(rp / (radius + highest))];
end

function q = osculating_perihelion(y)
mu = 132712440041.27942;
h = cross(y(1:3), y(4:6));
e = cross(y(4:6), h) / mu - y(1:3) / norm(y(1:3));
q = dot(h, h) / mu / (1 + norm(e));
end
