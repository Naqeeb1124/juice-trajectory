function list = search_backbones(sequence, options)
E = load('ephemeris.mat', 'radius');
day = 86400;
nb = numel(sequence);
t1_grid = options.first_epochs;
opts = options;
results = cell(1, numel(t1_grid));
parfor i = 1:numel(t1_grid)
    t1 = t1_grid(i);
    found = zeros(0, 3 * nb + 8);
    lim = opts.tof_limits;
    [n, C] = match_next_leg_mex(sequence(1), sequence(2), t1, [opts.max_first_vinf; 0; 0], true, ...
        t1 + lim(1, 1) * day, t1 + lim(2, 1) * day, opts.first_step * day, opts.max_revs(1), 0, 0);
    stack = cell(1, n);
    for k = 1:n
        stack{k} = struct('t', [t1 C(1, k)], 'N', C(2, k), 'b', C(3, k), 'vin', C(7:9, k), ...
            'v0', norm(C(4:6, k)), 'miss', 0, 'rp', []);
    end
    for leg = 2:nb - 1
        next = {};
        rp_min = E.radius(sequence(leg)) + opts.min_altitude(sequence(leg));
        for k = 1:numel(stack)
            s = stack{k};
            tn = s.t(end);
            hi = min(tn + lim(2, leg) * day, opts.latest_arrival);
            lo = tn + lim(1, leg) * day;
            if hi <= lo
                continue
            end
            [n, C] = match_next_leg_mex(sequence(leg), sequence(leg + 1), tn, s.vin, false, lo, hi, ...
                opts.step * day, opts.max_revs(leg), rp_min, opts.tolerance);
            for j = 1:n
                q = s;
                q.t(end + 1) = C(1, j);
                q.N(end + 1) = C(2, j);
                q.b(end + 1) = C(3, j);
                q.vin = C(7:9, j);
                q.miss = q.miss + abs(C(12, j));
                q.rp(end + 1) = C(11, j);
                if leg < nb - 1 || norm(q.vin) <= opts.max_arrival_vinf
                    next{end + 1} = q;
                end
            end
        end
        stack = next;
    end
    for k = 1:numel(stack)
        s = stack{k};
        row = [s.t s.N s.b s.v0 norm(s.vin) s.miss s.rp];
        row(end + 1:3 * nb + 8) = NaN;
        found(end + 1, :) = row;
    end
    results{i} = found;
end
list = vertcat(results{:});
end
