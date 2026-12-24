function sol = match_to_solution(x, q)
day = 86400;
ev = q.ev;
ne = numel(ev);
sol.events = ev;
sol.dv = zeros(3, ne);
sol.states = zeros(6, ne);
for e = 1:ne
    id = q.index{e};
    t = q.t_ref(e) + x(id(1)) * day;
    sol.events(e).t = t;
    if strcmp(ev(e).type, 'dsm')
        sol.dv(:, e) = x(id(2:4));
        t0 = sol.events(e - 1).t;
        y0 = sol.states(:, e - 1);
        b = ev(e - 1).body;
        if b ~= 1
            y0 = to_center(y0, t0, 1, b);
        else
            y0(4:6) = y0(4:6) + sol.dv(:, e - 1);
        end
        sol.states(:, e) = split_propagation(t0, y0, b, t, q.settings.options);
    else
        y = event_state(ev(e).type, [x(id(2:end)); q.fixed_dir(:, e)], ev(e).body, q.settings);
        sol.states(:, e) = to_center(y, t, ev(e).body, 1);
    end
end
sol.total_dv = sum(sqrt(sum(sol.dv.^2, 1)));
end
