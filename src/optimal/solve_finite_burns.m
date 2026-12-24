function solve_finite_burns(name)
root = setup_project();
load_kernels();
S = load(fullfile(root, 'build', ['nbody_' name '.mat']));
q = S.q;
x = S.x;
ne = numel(q.ev);
impulsive = S.info;
sol = S.sol;
h = S.h;
c = q.settings.engine.isp * 9.80665e-3;
q.settings.finite_burns = true;
for pass = 1:2
    mass = q.settings.wet_mass;
    n = 0;
    for e = 1:ne
        q.settings.burn_mass(e) = mass;
        if strcmp(q.ev(e).type, 'dsm')
            n = n + 1;
            mass = mass * exp(-norm(x(q.index{e}(2:4))) / c);
            [~, j] = min(abs(h.t - h.dsm(n).t));
            p = h.p(:, j);
            q.settings.burn_rate(:, e) = (h.p_dot(:, j) - dot(h.p_dot(:, j), p) * p / dot(p, p)) / norm(p);
        end
    end
    q.x0 = x;
    [x, gap] = close_gaps(q, false);
    [x, info] = optimize_match(q, x, 30);
    sol = finite_solution(x, q);
end
fprintf('%s impulsive %.6f m/s finite %.6f m/s gravity loss %.6f m/s, cost change %.3e m/s, optimality %.1e gap %.2e km\n', name, ...
    1e3 * impulsive.dv, 1e3 * info.dv, 1e3 * (info.dv - impulsive.dv), 1e3 * (info.cost - impulsive.cost), info.optimality, info.position_gap);
for b = sol.burns
    fprintf('  burn %s duration %.1f s mass %.2f to %.2f kg dv %.4f m/s\n', cspice_et2utc(b.centre, 'C', 0), b.duration, b.mass_before, b.mass_after, 1e3 * b.dv);
    fprintf('  switching function at ignition %.2e, centre %.2e, cut-off %.2e\n', b.switching);
end
save(fullfile(root, 'build', ['finite_' name '.mat']), 'sol', 'info', 'q', 'x');

    function s = finite_solution(x, q)
        s = match_to_solution(x, q);
        s.burns = struct('centre', {}, 'duration', {}, 'mass_before', {}, 'mass_after', {}, 'dv', {}, 'switching', {}, 'direction', {}, 'rate', {});
        for e = 1:ne
            if strcmp(q.ev(e).type, 'dsm')
                engine = q.settings.engine;
                engine.mass = q.settings.burn_mass(e);
                [~, burn] = burn_map(s.events(e).t, s.states(:, e), s.dv(:, e), q.settings.burn_rate(:, e), engine, q.settings.options);
                costate = costate_at(s, q, info, e);
                p = @(dt) norm(costate_shift(s, q, e, costate, dt)) - 1;
                s.burns(end + 1) = struct('centre', s.events(e).t, 'duration', burn.duration, 'mass_before', engine.mass, ...
                    'mass_after', burn.final_mass, 'dv', norm(s.dv(:, e)), ...
                    'switching', [p(-burn.duration / 2) p(0) p(burn.duration / 2)], ...
                    'direction', s.dv(:, e) / norm(s.dv(:, e)), 'rate', q.settings.burn_rate(:, e));
            end
        end
    end
end

function L = costate_at(s, q, info, e)
k = find(cellfun(@(l) any(l.chain == e), q.legs), 1);
leg = q.legs{k};
L = info.costate(:, k);
for c = numel(leg.chain):-1:find(leg.chain == e, 1)
    a = leg.chain(c);
    if c == numel(leg.chain)
        te = leg.t_mid;
    else
        te = s.events(leg.chain(c + 1)).t;
    end
    y = s.states(:, a);
    y(4:6) = y(4:6) + s.dv(:, a);
    [~, Y] = propagate_nbody_mex(s.events(a).t, [y; reshape([eye(6) zeros(6, 1)], 42, 1)], te, 1, q.settings.options, 1e-13, 1e-7, 0);
    L = reshape(Y(7:42), 6, 6).' * L;
end
end

function p = costate_shift(s, q, e, L, dt)
y = s.states(:, e);
y(4:6) = y(4:6) + s.dv(:, e);
[~, Y] = propagate_nbody_mex(s.events(e).t, [y; reshape([eye(6) zeros(6, 1)], 42, 1)], s.events(e).t + dt, 1, q.settings.options, 1e-13, 1e-7, 0);
P = reshape(Y(7:42), 6, 6);
z = P.' \ L;
p = z(4:6);
end
