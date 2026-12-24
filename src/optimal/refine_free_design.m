function refine_free_design()
root = setup_project();
load_kernels();
S = load(fullfile(root, 'build', 'nbody_night.mat'));
sol = S.sol;
q = S.q;
x = S.x;
info = S.info;
h = S.h;
for pass = 1:3
    [peak, t, direction] = primer_summary(sol, h);
    if peak < 1 + 1e-4
        break
    end
    trial = add_manoeuvre(sol, q, t, direction);
    [y, gap] = close_gaps(trial, false);
    if ~gap.converged
        break
    end
    [y, new_info] = optimize_match(trial, y, 60);
    fprintf('manoeuvre added: cost %.6f to %.6f km/s\n', info.cost, new_info.cost);
    if new_info.cost > info.cost - 1e-6
        break
    end
    q = trial;
    x = y;
    info = new_info;
    sol = match_to_solution(x, q);
    describe_nbody(sol, info);
    h = primer_history(sol, q, info, 0.2);
end
save(fullfile(root, 'build', 'nbody_free.mat'), 'sol', 'info', 'q', 'x', 'h');
end
