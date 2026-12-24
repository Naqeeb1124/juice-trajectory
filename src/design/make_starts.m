function [Z, lb, ub] = make_starts(p, count)
nb = numel(p.sequence);
nl = nb - 1;
day = 86400;
AU = 149597870.7;
mu = 132712440041.27942;
Z = [];
t_b = (p.backbone_epochs - p.t_ref) / day;
win = (p.launch_window - p.t_ref) / day;
last = (p.latest_arrival - p.t_ref) / day;
lb = [win(1); t_b(:) - 45];
ub = [win(2); min(t_b(:) + 45, last)];
lb(end) = t_b(end) - 250;
ub(end) = min(t_b(end) + 250, last);
m1 = p.dsm_count(1);
for k = 1:nl
    m = p.dsm_count(k);
    lb = [lb; 0.05 * ones(m, 1); -6 * ones(3 * m, 1)];
    ub = [ub; 0.95 * ones(m, 1); 6 * ones(3 * m, 1)];
end
if p.lega
    lb = [lb; 0.3; (1737.4 + p.moon_altitude_min) / 1000; -2 * pi];
    ub = [ub; 3.0; 30; 2 * pi];
end
tries = 0;
while size(Z, 2) < count && tries < 150 * count
    tries = tries + 1;
    t0 = win(1) + diff(win) * rand;
    t = t_b(:) + 12 * (2 * rand - 1);
    leg = t(1) - t0;
    if leg < 250 || leg > 850
        continue
    end
    [r0, v0] = heliocentric(p.t_ref + t0 * day, 4);
    dec = (p.declination(1) + diff(p.declination) * rand) * pi / 180;
    ra = 2 * pi * rand;
    e = 23.43929111 * pi / 180;
    q = [cos(dec) * cos(ra); cos(dec) * sin(ra); sin(dec)];
    d = [q(1); cos(e) * q(2) + sin(e) * q(3); -sin(e) * q(2) + cos(e) * q(3)];
    if (dot(d, r0) < 0) ~= p.night
        continue
    end
    v = v0 + p.launch_vinf_max * (0.8 + 0.2 * rand) * d;
    f = sort(0.1 + 0.8 * rand(1, m1));
    if m1 == 2 && f(2) - f(1) < 0.1
        continue
    end
    pos = zeros(3, m1);
    r = r0;
    tp = 0;
    ok = true;
    for j = 1:m1
        if j == 2
            [r1, ~] = heliocentric(p.t_ref + t(1) * day, 4);
            [v, ~, ok] = lambert_solve_mex(r, r1, (1 - f(1)) * leg * day, mu, 0, 0);
            if ~ok
                break
            end
        end
        [r, ~] = kepler_propagate(r, v, (f(j) - tp) * leg * day, mu);
        tp = f(j);
        pos(:, j) = r / AU;
    end
    if ~ok
        continue
    end
    z = [t0; t; f(:); pos(:)];
    for k = 2:nl
        m = p.dsm_count(k);
        if m > 0
            ta = p.t_ref + t(k - 1) * day;
            tb = p.t_ref + t(k) * day;
            [ra1, ~] = heliocentric(ta, p.sequence(k));
            [rb1, ~] = heliocentric(tb, p.sequence(k + 1));
            N = p.revs(m + 1, k);
            b = p.branch(m + 1, k);
            [va, ~, ok] = lambert_solve_mex(ra1, rb1, tb - ta, mu, N, b);
            g = 0.1 + 0.3 * rand;
            if ok
                rd = kepler_propagate(ra1, va, g * (tb - ta), mu);
            else
                rd = ra1;
            end
            z = [z; g; rd / AU];
        end
    end
    if p.lega
        rd = r;
        td = p.t_ref + (t0 + f(m1) * leg) * day;
        [z(2), moon] = scan_lunar_geometry(p, rd, td, t);
        z = [z; moon];
    end
    Z(:, end + 1) = min(max(z, lb), ub);
end
end

function [t_best, moon] = scan_lunar_geometry(p, rd, td, t)
day = 86400;
mu = 132712440041.27942;
t_best = t(1);
moon = [1; 2.5; 0];
best = Inf;
rv = heliocentric(p.t_ref + t(2) * day, p.sequence(3));
m = p.dsm_count(2);
for te = t(1) + (-14:0.25:14)
    [re, ve] = heliocentric(p.t_ref + te * day, 4);
    [~, vb, ok1] = lambert_solve_mex(rd, re, p.t_ref + te * day - td, mu, p.revs(p.dsm_count(1) + 1, 1), p.branch(p.dsm_count(1) + 1, 1));
    [va, ~, ok2] = lambert_solve_mex(re, rv, (t(2) - te) * day, mu, p.revs(m + 1, 2), p.branch(m + 1, 2));
    if ~(ok1 && ok2) || norm(vb - ve) > 6
        continue
    end
    for lead = [0.8 1.2]
        for rp = [2.05 3 5]
            for beta = (0:15) * pi / 8 - pi
                [vo, perigee, dt, ok] = lunar_earth_assist_mex(vb - ve, p.t_ref + (te - lead) * day, rp * 1000, beta);
                if ~ok || perigee < 6500
                    continue
                end
                miss = norm(vo - (va - ve)) + 0.5 * abs(dt / day - lead);
                if miss < best
                    best = miss;
                    t_best = te;
                    moon = [lead; rp; beta];
                end
            end
        end
    end
end
end

function [r, v] = heliocentric(t, body)
[rs, vs] = ephemeris_mex(t, 1);
[r, v] = ephemeris_mex(t, body);
r = r - rs;
v = v - vs;
end
