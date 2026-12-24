function [sol, info, q, x] = continue_to_nbody(s, change, iterations)
ev = design_to_events(s, 250);
set = default_shooting_settings(ev);
set.night = s.p.night;
set.launch_vinf_max = s.p.launch_vinf_max;
if ~isempty(change)
    set = change(set);
end
q = match_problem(ev, set);
[x, gap] = close_gaps(q, false);
if ~gap.converged
    sol = [];
    info = gap;
    return
end
[x, info] = optimize_match(q, x, iterations);
sol = match_to_solution(x, q);
sol.info = info;
end
