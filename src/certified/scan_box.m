function scan_box()
root = setup_project();
load_kernels();
start_pool();
p = certified_problem();
S = load(fullfile(root, 'build', 'certified.mat'));
day = 86400;
mu = 132712440041.27942;
departures = p.start(1) + (0:0.75:95) * day;
found = cell(1, numel(departures));
known = S.value;
parfor i = 1:numel(departures)
    found{i} = scan_departure(departures(i), p, known, mu, day);
end
routes = sortrows(vertcat(found{:}), 1);
fprintf('%d routes, the best costs %+.1f m/s relative to the certified solution\n', size(routes, 1), 1e3 * (routes(1, 1) - known));
save(fullfile(root, 'build', 'scan_box.mat'), 'routes');
end

function out = scan_departure(t1, p, known, mu, day)
out = zeros(0, 9);
[r1, v1] = from_sun(t1, 4);
for t2 = p.start(2) + (0:0.75:95) * day
    [r2, v2] = from_sun(t2, 3);
    for b = 0:2
        [va, vb, ok] = lambert_solve_mex(r1, r2, t2 - t1, mu, double(b > 0), b);
        first = norm(va - v1);
        if ~ok || p.leverage * first + 16.7 > known + 0.02
            continue
        end
        [n3, A] = match_next_leg_mex(3, 4, t2, vb - v2, false, p.start(3), p.start(3) + p.span_days(3) * day, 1.5 * day, 1, p.periapsis(2), 0);
        for a = 1:n3
            [n4, B] = match_next_leg_mex(4, 4, A(1, a), A(7:9, a), false, p.start(4), p.start(4) + p.span_days(4) * day, 1.5 * day, 2, p.periapsis(3), 0);
            for c = 1:n4
                [n5, C] = match_next_leg_mex(4, 7, B(1, c), B(7:9, c), false, p.start(5), p.start(5) + p.span_days(5) * day, 0.4 * day, 0, p.periapsis(4), 0);
                for d = 1:n5
                    cost = p.leverage * first + sqrt(sum(C(7:9, d).^2) + 2 * p.mu(5) / p.jupiter_periapsis);
                    out(end + 1, :) = [cost t1 t2 A(1, a) B(1, c) C(1, d) b first norm(C(7:9, d))];
                end
            end
        end
    end
end
end

function [r, v] = from_sun(t, b)
[rs, vs] = ephemeris_mex(t, 1);
[r, v] = ephemeris_mex(t, b);
r = r - rs;
v = v - vs;
end
