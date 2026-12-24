function ev = events_from_solution(sol)
ev = struct('type', {}, 't', {}, 'body', {}, 'state', {}, 'position', {}, 'back', {}, 'forward', {});
for e = 1:numel(sol.events)
    k = sol.events(e);
    if strcmp(k.type, 'dsm')
        state = sol.dv(:, e);
    else
        state = to_center(sol.states(:, e), k.t, 1, k.body);
    end
    ev(end + 1) = struct('type', k.type, 't', k.t, 'body', k.body, 'state', state, 'position', [], 'back', 0, 'forward', 0);
end
end
