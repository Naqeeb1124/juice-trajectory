function out = stage1_known_dates()
c = body_constants();
bodies = {'Earth', 'Venus', 'Earth', 'Earth', 'Jupiter'};
utc = {'2024-08-20T21:56:14', '2025-08-31T05:28:51', '2026-09-28T11:45:12', '2029-01-17T18:33:18', '2031-07-20T12:00:00'};
et = cspice_str2et(utc);
n = numel(bodies);
for k = 1:n
    [r(:, k), vp(:, k)] = body_state(bodies{k}, et(k));
end
out.et = et;
out.legs = cell(1, n - 1);
for k = 1:n - 1
    list = lambert_all(r(:, k), r(:, k + 1), et(k + 1) - et(k), c.mu.Sun, 4);
    for j = 1:numel(list)
        list(j).vinf_out = list(j).v1 - vp(:, k);
        list(j).vinf_in = list(j).v2 - vp(:, k + 1);
        fprintf('%-8s-> %-8s N=%d branch=%d angle=%8.3f vinf_out=%8.4f vinf_in=%8.4f a=%7.4f AU\n', ...
            bodies{k}, bodies{k + 1}, list(j).N, list(j).branch, list(j).info.angle_deg, ...
            norm(list(j).vinf_out), norm(list(j).vinf_in), list(j).info.a / c.au);
    end
    out.legs{k} = list;
end
combos = cell(1, n - 1);
for k = 1:n - 1
    combos{k} = 1:numel(out.legs{k});
end
[A, B, C, D] = ndgrid(combos{:});
idx = [A(:) B(:) C(:) D(:)];
cost = zeros(size(idx, 1), 1);
for m = 1:size(idx, 1)
    for k = 1:n - 2
        in = out.legs{k}(idx(m, k)).vinf_in;
        go = out.legs{k + 1}(idx(m, k + 1)).vinf_out;
        cost(m) = cost(m) + abs(norm(in) - norm(go));
    end
end
[cost, order] = sort(cost);
idx = idx(order, :);
out.ranked = idx;
out.ranked_mismatch = cost;
fprintf('best sums of V-infinity mismatch (km/s): %s\n', mat2str(cost(1:min(5, end))', 5));
best = idx(1, :);
for k = 1:n - 2
    name = bodies{k + 1};
    g = flyby_geometry(out.legs{k}(best(k)).vinf_in, out.legs{k + 1}(best(k + 1)).vinf_out, c.mu.(name), c.radius.(name));
    fprintf('flyby %-7s mismatch %+8.4f km/s turn %7.3f deg altitude %9.1f km\n', name, g.mismatch, g.turn * 180 / pi, g.altitude);
    out.flybys(k) = g;
end
end
