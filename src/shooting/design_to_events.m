function ev = design_to_events(s, launch_altitude)
E = load('ephemeris.mat', 'mu', 'radius');
p = s.p;
q = s.q;
nb = numel(p.sequence);
ev = struct('type', {}, 't', {}, 'body', {}, 'state', {}, 'position', {}, 'back', {}, 'forward', {});
ev(end + 1) = struct('type', 'launch', 't', q.epochs(1), 'body', 4, 'state', launch_state(s.launch_vinf, launch_altitude), ...
    'position', [], 'back', 0, 'forward', 4);
for k = 1:nb - 1
    T = q.epochs(k + 1) - q.epochs(k);
    for j = 1:p.dsm_count(k)
        ev(end + 1) = struct('type', 'dsm', 't', q.epochs(k) + q.fraction(j, k) * T, 'body', 1, 'state', s.dv(:, j, k), ...
            'position', q.position(:, j, k) * 149597870.7, 'back', 0, 'forward', 0);
    end
    b = p.sequence(k + 1);
    if k + 1 == nb
        rp = p.jupiter_orbit(1) * 71492;
        vi = s.arrival_vinf;
        pole = [-0.0146; -0.0355; 0.9993];
        n = pole - dot(pole, vi) * vi / norm(vi)^2;
        n = n / norm(n);
        ecc = 1 + rp * norm(vi)^2 / E.mu(7);
        half = asin(1 / ecc);
        vo = cos(2 * half) * vi + sin(2 * half) * cross(n, vi);
        ev(end + 1) = struct('type', 'arrival', 't', q.epochs(nb), 'body', 7, 'state', periapsis_state(vi, vo, rp, E.mu(7)), ...
            'position', [], 'back', 60, 'forward', 0);
    else
        vin = s.arcs(6:8, p.dsm_count(k) + 1, k) - s.states(4:6, k + 1);
        vout = s.arcs(3:5, 1, k + 1) - s.states(4:6, k + 1);
        if k == 1 && p.lega
            tm = s.lega.t_moon;
            [~, ~, ~, ~, ~, after] = lunar_earth_assist_mex(vin, tm, q.lega(2) * 1000, q.lega(3));
            [re, ve] = ephemeris_mex(tm, 4);
            [rm, vm] = ephemeris_mex(tm, 5);
            w = vm - ve;
            R = norm(rm - re);
            i_r = (rm - re) / R;
            sp = norm(vin);
            D = sqrt(E.mu(4) / (R * (1 - dot(i_r, vin / sp))) + sp^2 / 4);
            u = (D + sp / 2) * vin / sp - (D - sp / 2) * i_r - w;
            ev(end + 1) = struct('type', 'flyby', 't', tm, 'body', 5, ...
                'state', periapsis_state(u, after(4:6) - w, q.lega(2) * 1000, E.mu(5)), 'position', [], 'back', 3, 'forward', 4);
        else
            ev(end + 1) = struct('type', 'flyby', 't', q.epochs(k + 1), 'body', b, ...
                'state', periapsis_state(vin, vout, s.rp(k + 1), E.mu(b)), 'position', [], 'back', 4, 'forward', 4);
        end
    end
end
end
