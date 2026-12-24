function run_certified_search(finest)
root = setup_project();
load_kernels();
start_pool();
p = certified_problem();
p.workers = 8;
revs = [1 2; 0 0; 1 2; 0 0];
guess = cspice_str2et({'2024-08-24T00:00:00', '2025-09-01T00:00:00', '2026-10-01T00:00:00', '2029-01-20T00:00:00', '2031-10-01T00:00:00'});
[t, value] = best_ballistic(p, guess, revs);
r = prove_existence(p, t, revs);
fprintf('best dates %s\n', strjoin(cellstr(cspice_et2utc(t, 'C', 0)).', ', '));
fprintf('existence proved %d, cost between %.9f and %.9f km/s\n', r.proved, r.value.lo, r.value.hi);
c = certify_optimum(p, r.value.hi, finest);
save(fullfile(root, 'build', 'certified.mat'), 't', 'value', 'r', 'c', 'p');
end
