function [sol, info, q, x] = solve_fixed_design(s, iterations)
launch = cspice_str2et('2023-04-14T12:41:00');
moon_altitude = 750;
ev = design_to_events(s, 250);
set = default_shooting_settings(ev);
set.night = false;
set.launch_vinf_max = 2.5;
is_moon = [ev.body] == 5;
q = match_problem(ev, set);
[x, gap] = close_gaps(q, false);
if ~gap.converged
    error('fixed:gap', 'Start did not close: %.3e km', gap.position_gap);
end
q.settings.min_altitude(is_moon) = moon_altitude;
q.settings.max_altitude(is_moon) = moon_altitude;
start = q.t_ref(1) + x(q.index{1}(1)) * 86400;
steps = max(1, ceil(abs(launch - start) / (2 * 86400)));
for k = 1:steps
    x(q.index{1}(1)) = (start + (launch - start) * k / steps - q.t_ref(1)) / 86400;
    qk = q;
    qk.x0 = x;
    qk.settings.freeze = q.index{1}(1);
    [x, gap] = close_gaps(qk, false);
    if ~gap.converged
        error('fixed:launch', 'Launch shift did not close: %.3e km', gap.position_gap);
    end
end
q.settings.fix_launch = true;
[x, info] = optimize_match(q, x, iterations);
sol = match_to_solution(x, q);
end
