function run_nbody_design(mode)
root = setup_project();
load_kernels();
D = load(fullfile(root, 'build', 'design_joi_main.mat'));
night = cellfun(@(s) s.p.night, D.optima);
lega = cellfun(@(s) s.p.lega, D.optima);
switch mode
    case 'night'
        s = D.optima{find(night & lega, 1)};
        [sol, info, q, x] = continue_to_nbody(s, [], 60);
    case 'day'
        s = D.optima{find(~night & lega, 1)};
        [sol, info, q, x] = continue_to_nbody(s, [], 60);
    case 'fixed'
        s = D.optima{find(~night & lega, 1)};
        [sol, info, q, x] = solve_fixed_design(s, 60);
end
describe_nbody(sol, info);
h = primer_history(sol, q, info, 0.2);
for d = h.dsm
    fprintf('  primer at %s magnitude %.8f angle %.1e deg slope %.1e per day\n', cspice_et2utc(d.t, 'C', 0), d.magnitude, d.angle_deg, d.slope_per_day);
end
allowed = true(size(h.t));
for e = 1:numel(sol.events)
    if ~strcmp(sol.events(e).type, 'dsm')
        dt = (h.t - sol.events(e).t) / 86400;
        allowed = allowed & ~(dt > -3 & dt < 7);
    end
end
[m, j] = max(h.magnitude .* allowed);
fprintf('  largest primer outside operational exclusion %.5f at %s\n', m, cspice_et2utc(h.t(j), 'C', 0));
save(fullfile(root, 'build', ['nbody_' mode '.mat']), 'sol', 'info', 'q', 'x', 'h');
end
