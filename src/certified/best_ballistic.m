function [t, value, detail] = best_ballistic(p, guess, revs)
day = 86400;
mu = 132712440041.27942;
o = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', 'ConstraintTolerance', 1e-11, 'OptimalityTolerance', 1e-10, 'StepTolerance', 1e-13, ...
    'MaxIterations', 400, 'FiniteDifferenceType', 'central', 'FiniteDifferenceStepSize', 1e-6);
t0 = guess;
x = fmincon(@(x) cost(x), zeros(5, 1), [], [], [], [], [], [], @(x) limits(x), o);
x = fmincon(@(x) cost(x), x, [], [], [], [], [], [], @(x) limits(x), o);
t = t0 + x.' * day;
value = cost(x);
[~, detail] = chain(x);

    function [d, r] = chain(x)
        t = t0 + x(:).' * day;
        for k = 1:5
            [rs, vs] = ephemeris_mex(t(k), 1);
            [a, b] = ephemeris_mex(t(k), p.bodies(k));
            R(:, k) = a - rs;
            V(:, k) = b - vs;
        end
        for k = 1:4
            [a, b, ok] = lambert_solve_mex(R(:, k), R(:, k + 1), t(k + 1) - t(k), mu, revs(k, 1), revs(k, 2));
            if ~ok
                a = 100 * ones(3, 1);
                b = -a;
            end
            r.out(:, k) = a - V(:, k);
            r.in(:, k + 1) = b - V(:, k + 1);
        end
        d = r;
    end

    function f = cost(x)
        r = chain(x);
        f = p.leverage * norm(r.out(:, 1)) + sqrt(sum(r.in(:, 5).^2) + 2 * p.mu(5) / p.jupiter_periapsis);
    end

    function [c, ce] = limits(x)
        r = chain(x);
        c = zeros(3, 1);
        ce = c;
        for k = 2:4
            a = r.in(:, k);
            b = r.out(:, k);
            ce(k - 1) = norm(a) - norm(b);
            c(k - 1) = 1 - 2 / (1 + p.periapsis(k) * dot(a, a) / p.mu(k))^2 - dot(a, b) / (norm(a) * norm(b));
        end
    end
end
