function [dv, flyby, arcs, states] = mga_evaluate(bodies, epochs, dsm_count, dsm_fraction, dsm_position, revs, branch)
nb = numel(bodies);
nl = nb - 1;
AU = 149597870.7;
dv = zeros(3, 3, nl);
flyby = zeros(8, nb);
arcs = zeros(8, 4, nl);
states = zeros(6, nb);
mu = 132712440041.27942;
rp = zeros(3, nb);
vp = zeros(3, nb);
for k = 1:nb
    [rs, vs] = ephemeris(epochs(k), 1);
    [r, v] = ephemeris(epochs(k), bodies(k));
    rp(:, k) = r - rs;
    vp(:, k) = v - vs;
    states(:, k) = [rp(:, k); vp(:, k)];
end
vin = zeros(3, nb);
vout = zeros(3, nb);
for k = 1:nl
    T = epochs(k + 1) - epochs(k);
    m = dsm_count(k);
    r1 = rp(:, k);
    t1 = 0;
    v_prev = zeros(3, 1);
    for j = 1:m + 1
        if j <= m
            r2 = dsm_position(:, j, k) * AU;
            t2 = dsm_fraction(j, k) * T;
        else
            r2 = rp(:, k + 1);
            t2 = T;
        end
        [v1, v2, ok] = lambert_solve(r1, r2, t2 - t1, mu, revs(j, k), branch(j, k));
        if ~ok
            v1 = 1e3 * ones(3, 1);
            v2 = -1e3 * ones(3, 1);
        end
        if j == 1
            vout(:, k) = v1 - vp(:, k);
        else
            dv(:, j - 1, k) = v1 - v_prev;
        end
        q = arc_minimum_distance(r1, v1, r2, v2, t2 - t1, mu);
        arcs(:, j, k) = [q / AU; double(ok); v1; v2];
        v_prev = v2;
        r1 = r2;
        t1 = t2;
    end
    vin(:, k + 1) = v_prev - vp(:, k + 1);
end
for k = 1:nb
    a = norm(vin(:, k));
    b = norm(vout(:, k));
    turn = 0;
    if k > 1 && k < nb
        turn = atan2(norm(cross(vin(:, k), vout(:, k))), dot(vin(:, k), vout(:, k)));
    end
    flyby(:, k) = [a; b; turn; vout(:, k); 0; 0];
end
flyby(4:6, nb) = vin(:, nb);
end

function q = arc_minimum_distance(r1, v1, r2, v2, tof, mu)
q = min(norm(r1), norm(r2));
energy = dot(v1, v1) / 2 - mu / norm(r1);
h = cross(r1, v1);
ecc = sqrt(max(0, 1 + 2 * energy * dot(h, h) / mu^2));
rperi = dot(h, h) / mu / (1 + ecc);
inbound = dot(r1, v1) < 0;
outbound = dot(r2, v2) > 0;
long = false;
if energy < 0
    a = -mu / (2 * energy);
    long = tof >= 2 * pi * sqrt(a^3 / mu);
    if ~long && ~(inbound && outbound)
        if inbound == ~outbound
            e_cos1 = 1 - norm(r1) / a;
            e_cos2 = 1 - norm(r2) / a;
            s1 = dot(r1, v1) / sqrt(mu * a);
            s2 = dot(r2, v2) / sqrt(mu * a);
            E1 = atan2(s1, e_cos1);
            E2 = atan2(s2, e_cos2);
            M1 = E1 - s1;
            M2 = E2 - s2;
            travelled = M2 - M1;
            if travelled < 0
                long = true;
            end
        end
    end
end
if long || (inbound && outbound)
    q = rperi;
end
end
