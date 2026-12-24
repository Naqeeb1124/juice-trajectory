function [count, out] = match_next_leg(body1, body2, t1, vinf_in, first, t2_min, t2_max, step, N_max, rp_min, tolerance)
MAXC = 60;
out = zeros(12, MAXC);
count = 0;
mu = 132712440041.27942;
mu_body = body_mu(body1);
[rs, vs] = ephemeris(t1, 1);
[r, v] = ephemeris(t1, body1);
r1 = r - rs;
v1p = v - vs;
target = norm(vinf_in);
m = floor((t2_max - t2_min) / step) + 1;
R2 = zeros(3, m);
V2 = zeros(3, m);
for k = 1:m
    [rs, vs] = ephemeris(t2_min + (k - 1) * step, 1);
    [r, v] = ephemeris(t2_min + (k - 1) * step, body2);
    R2(:, k) = r - rs;
    V2(:, k) = v - vs;
end
for N = 0:N_max
    for b = 0:2
        if (N == 0) ~= (b == 0)
            continue
        end
        g0 = NaN;
        g1 = NaN;
        for k = 1:m
            t2 = t2_min + (k - 1) * step;
            [va, ~, ok] = lambert_solve(r1, R2(:, k), t2 - t1, mu, N, b);
            g = NaN;
            if ok
                g = norm(va - v1p) - target;
            end
            hit = false;
            tc = t2;
            if first
                hit = ok && g <= 0;
            elseif ~isnan(g) && ~isnan(g1) && g * g1 <= 0 && abs(g - g1) < 5
                lo = t2 - step;
                hi = t2;
                glo = g1;
                for it = 1:40
                    tc = 0.5 * (lo + hi);
                    gm = mismatch(r1, v1p, t1, tc, body2, N, b, target, mu);
                    if isnan(gm) || hi - lo < 1
                        break
                    end
                    if gm * glo > 0
                        lo = tc;
                        glo = gm;
                    else
                        hi = tc;
                    end
                end
                hit = true;
            elseif ~isnan(g) && ~isnan(g1) && ~isnan(g0) && abs(g1) < abs(g) && abs(g1) < abs(g0) && abs(g1) < tolerance && g * g1 > 0 && g1 * g0 > 0
                tc = t2 - step;
                hit = true;
            end
            g0 = g1;
            g1 = g;
            if hit && count < MAXC
                [rs, vs] = ephemeris(tc, 1);
                [r, v] = ephemeris(tc, body2);
                [va, vb, ok] = lambert_solve(r1, r - rs, tc - t1, mu, N, b);
                if ok
                    vo = va - v1p;
                    vi = vb - (v - vs);
                    turn = 0;
                    rp = 1e9;
                    if ~first
                        turn = atan2(norm(cross(vinf_in, vo)), dot(vinf_in, vo));
                        rp = mu_body / (norm(vo) * target) * (1 / max(sin(turn / 2), 1e-9) - 1);
                    end
                    if first || rp >= rp_min
                        count = count + 1;
                        out(:, count) = [tc; N; b; vo; vi; turn; rp; norm(vo) - target];
                    end
                end
            end
        end
    end
end
end

function g = mismatch(r1, v1p, t1, t2, body2, N, b, target, mu)
[rs, ~] = ephemeris(t2, 1);
[r, ~] = ephemeris(t2, body2);
[va, ~, ok] = lambert_solve(r1, r - rs, t2 - t1, mu, N, b);
g = NaN;
if ok
    g = norm(va - v1p) - target;
end
end

function m = body_mu(body)
E = coder.load('ephemeris.mat', 'mu');
m = E.mu(body);
end
