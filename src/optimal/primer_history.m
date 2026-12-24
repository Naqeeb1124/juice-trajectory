function h = primer_history(sol, q, info, kappa)
h.t = [];
h.p = [];
h.p_dot = [];
h.leg = [];
h.dsm = struct('t', {}, 'magnitude', {}, 'angle_deg', {}, 'slope_per_day', {});
o = q.settings.options;
for k = 1:numel(q.legs)
    leg = q.legs{k};
    list = [leg.chain leg.target];
    costate = info.costate(:, k);
    for c = 1:numel(list) - 1
        a = list(c);
        b = list(c + 1);
        ya = sol.states(:, a);
        ta = sol.events(a).t;
        tb = sol.events(b).t;
        if strcmp(sol.events(a).type, 'dsm')
            ya(4:6) = ya(4:6) + sol.dv(:, a);
        end
        if b == leg.target
            [t1, Y1] = sample_arc(ta, ya, leg.t_mid, o, kappa, false);
            [t2, Y2] = sample_arc(tb, sol.states(:, b), leg.t_mid, o, kappa, false);
            pieces = {t1, Y1, true; t2, Y2, false};
        else
            [t1, Y1] = sample_arc(ta, ya, tb, o, kappa, false);
            pieces = {t1, Y1, true};
        end
        for m = 1:size(pieces, 1)
            t = pieces{m, 1};
            Y = pieces{m, 2};
            L = zeros(6, numel(t));
            if pieces{m, 3}
                order = numel(t):-1:2;
                if b == leg.target
                    L(:, end) = costate;
                else
                    L(:, end) = costate_after(list, c + 1, sol, leg, costate, o);
                end
                for j = order
                    L(:, j - 1) = step_transition(t(j - 1), Y(:, j - 1), t(j), o).' * L(:, j);
                end
            else
                L(:, 1) = costate;
                for j = 2:numel(t)
                    L(:, j) = step_transition(t(j), Y(:, j), t(j - 1), o).' * L(:, j - 1);
                end
            end
            h.t = [h.t t];
            h.p = [h.p L(4:6, :)];
            h.p_dot = [h.p_dot -L(1:3, :)];
            h.leg = [h.leg k * ones(1, numel(t))];
        end
        if strcmp(sol.events(b).type, 'dsm')
            Lb = costate_after(list, c + 1, sol, leg, costate, o);
            d = sol.dv(:, b) / norm(sol.dv(:, b));
            h.dsm(end + 1) = struct_row(sol.events(b).t, norm(Lb(4:6)), acosd(min(1, dot(Lb(4:6), d) / norm(Lb(4:6)))), ...
                dot(-Lb(1:3), Lb(4:6)) / norm(Lb(4:6)) * 86400);
        end
    end
end
[h.t, order] = sort(h.t);
h.p = h.p(:, order);
h.p_dot = h.p_dot(:, order);
h.leg = h.leg(order);
h.magnitude = sqrt(sum(h.p.^2, 1));
end

function s = struct_row(t, magnitude, angle, slope)
s = struct('t', t, 'magnitude', magnitude, 'angle_deg', angle, 'slope_per_day', slope);
end

function L = costate_after(list, position, sol, leg, costate, o)
L = costate;
for c = numel(list) - 1:-1:position
    a = list(c);
    ya = sol.states(:, a);
    ya(4:6) = ya(4:6) + sol.dv(:, a);
    if c == numel(list) - 1
        te = leg.t_mid;
    else
        te = sol.events(list(c + 1)).t;
    end
    L = step_transition(sol.events(a).t, ya, te, o).' * L;
end
end

function P = step_transition(t0, y0, t1, o)
[~, Y] = propagate_nbody_mex(t0, [y0; reshape([eye(6) zeros(6, 1)], 42, 1)], t1, 1, o, 1e-12, 1e-6, 0);
P = reshape(Y(7:42), 6, 6);
end
