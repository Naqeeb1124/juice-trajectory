function confirm_with_casadi(name, kappa, tolerance)
root = setup_project();
load_kernels();
S = load(fullfile(root, 'build', ['nbody_' name '.mat']));
sol = S.sol;
set = S.q.settings;
set.print_level = 0;
set.max_iter = 25;
set.tol = tolerance;
set.warm_start = true;
set.fix_launch = strcmp(name, 'fixed');
ne = numel(sol.events);
if numel(set.min_altitude) ~= ne
    error('confirm:size', 'Settings do not match the events.');
end
for pass = 1:1
    ref = reference_from_solution(sol, set.options, kappa);
    out = solve_shooting(ref, set);
    fprintf('%s pass %d my optimum in the CasADi problem: stationarity %.2e infeasibility %.2e at node %d of constraint %d time %s\n', name, pass, out.initial_stationarity, out.initial_infeasibility, out.worst_node, out.worst_constraint, cspice_et2utc(ref.t(out.worst_node), 'C', 0));
    fprintf('%s pass %d %s iterations %d nodes %d dv %.4f m/s cost %.7f km/s defect %.2e km\n', name, pass, out.status, ...
        out.iterations, numel(ref.t), 1e3 * out.total_dv, out.cost, out.max_defect_km);
    sol = recentre_solution(out, set.options);
end
fprintf('%s matched solution dv %.4f m/s cost %.7f km/s\n', name, 1e3 * S.info.dv, S.info.cost);
for e = 1:ne
    fprintf('  %-8s %s difference %.1f s\n', sol.events(e).type, cspice_et2utc(sol.events(e).t, 'C', 0), sol.events(e).t - S.sol.events(e).t);
end
save(fullfile(root, 'build', ['casadi_' name '.mat']), 'out');
end
