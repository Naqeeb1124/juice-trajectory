function list = lambert_all(r1, r2, tof, mu, N_max)
count = 0;
list = repmat(struct('N', 0, 'branch', 0, 'v1', nan(3, 1), 'v2', nan(3, 1), 'info', struct()), 1, 2 * N_max + 1);
for N = 0:N_max
    branches = 1:2;
    if N == 0
        branches = 0;
    end
    for b = branches
        [v1, v2, ok, info] = lambert_solve(r1, r2, tof, mu, N, b);
        if ok
            count = count + 1;
            list(count) = struct('N', N, 'branch', b, 'v1', v1, 'v2', v2, 'info', info);
        end
    end
end
list = list(1:count);
end
