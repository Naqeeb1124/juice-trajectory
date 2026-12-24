function ref = reference_from_solution(sol, options, kappa)
ev = sol.events;
ne = numel(ev);
ref.t = ev(1).t;
ref.Y = sol.states(:, 1);
ref.event_node = ones(1, ne);
for e = 1:ne - 1
    y0 = sol.states(:, e);
    if strcmp(ev(e).type, 'dsm')
        y0(4:6) = y0(4:6) + sol.dv(:, e);
    end
    if strcmp(ev(e + 1).type, 'dsm')
        [t, Y] = sample_arc(ev(e).t, y0, ev(e + 1).t, options, kappa, false);
        ref.t = [ref.t t(2:end)];
        ref.Y = [ref.Y Y(:, 2:end)];
    else
        middle = 0.5 * (ev(e).t + ev(e + 1).t);
        [ta, Ya] = sample_arc(ev(e).t, y0, middle, options, kappa, false);
        [tb, Yb] = sample_arc(ev(e + 1).t, sol.states(:, e + 1), middle, options, kappa, false);
        ref.t = [ref.t ta(2:end) tb(2:end)];
        ref.Y = [ref.Y Ya(:, 2:end) Yb(:, 2:end)];
    end
    ref.event_node(e + 1) = numel(ref.t);
end
ref.dv = sol.dv;
ref.events = ev;
ref.perihelion_node = find_perihelion_nodes(ref);
end
