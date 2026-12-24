function s = mga_solution(z, p)
persistent E
if isempty(E)
    E = load('ephemeris.mat', 'mu', 'radius');
end
q = mga_unpack(z, p);
[dv, flyby, arcs, states] = mga_evaluate_mex(p.sequence, q.epochs, p.dsm_count, q.fraction, q.position, p.revs, p.branch);
nb = numel(p.sequence);
s.q = q;
s.dv = dv;
s.dv_norm = squeeze(sqrt(sum(dv.^2, 1)));
s.vinf_in = flyby(1, :);
s.vinf_out = flyby(2, :);
s.turn = flyby(3, :);
s.launch_vinf = flyby(4:6, 1);
s.arrival_vinf = flyby(4:6, nb);
s.states = states;
s.perihelion = inf;
s.perihelion_by_arc = [];
s.feasible_arcs = true;
for k = 1:nb - 1
    for j = 1:p.dsm_count(k) + 1
        s.perihelion_by_arc(end + 1) = arcs(1, j, k);
        s.feasible_arcs = s.feasible_arcs && arcs(2, j, k) > 0;
    end
end
s.perihelion = min(s.perihelion_by_arc);
eps_eq = 23.43929111 * pi / 180;
v = s.launch_vinf;
s.launch_declination = asin((sin(eps_eq) * v(2) + cos(eps_eq) * v(3)) / norm(v)) * 180 / pi;
s.rp = zeros(1, nb);
for k = 2:nb - 1
    b = p.sequence(k);
    s.rp(k) = E.mu(b) / (s.vinf_in(k) * s.vinf_out(k)) * (1 / max(1e-9, sin(s.turn(k) / 2)) - 1);
end
s.altitude = s.rp - [0 E.radius(p.sequence(2:nb - 1)) 0];
s.arcs = arcs;
s.lega = [];
if p.lega
    in = arcs(6:8, p.dsm_count(1) + 1, 1) - states(4:6, 2);
    out = arcs(3:5, 1, 2) - states(4:6, 2);
    t_moon = q.epochs(2) - q.lega(1) * 86400;
    [vo, perigee, dt, ok, vm] = lunar_earth_assist_mex(in, t_moon, q.lega(2) * 1000, q.lega(3));
    s.lega = struct('residual', vo - out, 'perigee', perigee, 'time_residual', dt / 86400 - q.lega(1), 'ok', ok, ...
        't_moon', t_moon, 'moon_altitude', q.lega(2) * 1000 - E.radius(5), 'vinf_moon', vm);
    s.altitude(2) = perigee - E.radius(4);
end
s.total_dv = sum(s.dv_norm(:));
mu_j = E.mu(7);
rj = 71492;
w = p.jupiter_orbit * rj;
vp = sqrt(2 * mu_j * (1 / w(1) - 1 / (w(1) + w(2))));
s.joi = sqrt(sum(s.arrival_vinf.^2) + 2 * mu_j / w(1)) - vp;
end
