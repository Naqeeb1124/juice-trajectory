function sol = recentre_solution(sol, options)
day = 86400;
ev = sol.events;
sol.states = sol.Y(:, sol.event_node);
for e = 1:numel(ev)
    t = sol.t(sol.event_node(e));
    if strcmp(ev(e).type, 'flyby')
        b = ev(e).body;
        y = to_center(sol.states(:, e), t, 1, b);
        ts = t;
        if dot(y(1:3), y(4:6)) >= 0
            ts = t - 0.3 * day;
            [~, y] = propagate_nbody_mex(t, y, ts, b, options, 1e-13, 1e-7, 0);
        end
        [~, ~, ~, te, ye] = propagate_nbody_mex(ts, y, ts + 0.6 * day, b, options, 1e-13, 1e-7, b);
        if ~isnan(te)
            t = te;
            sol.states(:, e) = to_center(ye, te, b, 1);
        end
    end
    sol.events(e).t = t;
end
end
