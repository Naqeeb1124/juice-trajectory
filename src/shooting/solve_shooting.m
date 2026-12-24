function out = solve_shooting(ref, settings)
import casadi.*
E = load('ephemeris.mat', 'mu', 'radius');
day = 86400;
options = settings.options;
n = numel(ref.t);
m = n - 1;
ev = ref.events;
ne = numel(ev);
node = ref.event_node;
L = zeros(1, n);
V = zeros(1, n);
for k = 1:n
    [w, d] = dynamic_frequency(ref.t(k), ref.Y(:, k));
    L(k) = 1e-2 * d;
    V(k) = L(k) * w;
end
S = [repmat(L, 3, 1); repmat(V, 3, 1)];
h_ref = diff(ref.t);
W = body_table(ref.t(1:m), h_ref);
rs = zeros(1, m);
for k = 1:m
    [rsun, ~] = ephemeris_mex(ref.t(k), 1);
    rearth = ephemeris_mex(ref.t(k), 4) - rsun;
    rs(k) = norm(ref.Y(1:3, k) - rearth) < 2e6;
end
X = MX.sym('X', 6, n);
tau = MX.sym('tau', ne);
D = MX.sym('D', 3, ne);
A1 = zeros(n, ne);
for e = 1:ne - 1
    for j = node(e):node(e + 1)
        f = (ref.t(j) - ref.t(node(e))) / (ref.t(node(e + 1)) - ref.t(node(e)));
        A1(j, :) = 0;
        A1(j, e) = 1 - f;
        A1(j, e + 1) = f;
    end
end
shift = DM(sparse(A1)) * tau * day;
t_node = DM(ref.t(:)) + shift;
h = DM(h_ref(:)) + shift(2:n) - shift(1:m);
Y = DM(ref.Y) + X .* DM(S);
kick = MX.zeros(6, m);
is_dsm = strcmp({ev.type}, 'dsm');
G = zeros(ne, m);
for e = find(is_dsm)
    G(e, node(e)) = 1;
end
kick = [MX(DM(sparse(3, m))); D * DM(sparse(G))];
step = shooting_step(options);
mapped = step.map(m);
YN = mapped(Y(:, 1:m) + kick, t_node(1:m).', h.', DM(W), DM(rs));
defect = (Y(:, 2:n) - YN) ./ DM(S(:, 2:n));
g = {defect(:)};
lbg = zeros(6 * m, 1);
ubg = zeros(6 * m, 1);
dW = @(e) body_taylor(W, node(e), ev(e).body, tau(e) * day);
[P0, V0] = dW(1);
r = Y(1:3, 1) - P0;
v = Y(4:6, 1) - V0;
rp = E.radius(4) + settings.launch_altitude;
R = norm_2(r);
vinf2 = v.' * v - 2 * E.mu(4) / R;
ecc = 1 + R * vinf2 / E.mu(4);
pole = [0; 0.397777155931914; 0.917482062069182];
i_s = -1 / ecc * r / R + sqrt(1 - 1 / ecc^2) * v / norm_2(v);
sin_dec = pole.' * i_s;
plane = cross(cross(r / R, v / norm_2(v)), i_s).' * pole;
g = [g, {R / rp - 1, r.' * v / (rp * 11), vinf2, sin_dec, plane}];
lbg = [lbg; 0; 0; 0; sind(settings.declination(1)); 0];
ubg = [ubg; 0; 0; settings.launch_vinf_max^2; sind(settings.declination(2)); 0];
for e = 2:ne
    j = node(e);
    if strcmp(ev(e).type, 'flyby')
        b = ev(e).body;
        [Pb, Vb] = dW(e);
        r = Y(1:3, j) - Pb;
        v = Y(4:6, j) - Vb;
        yb = to_center(ref.Y(:, j), ref.t(j), 1, b);
        g = [g, {r.' * v / (norm(yb(1:3)) * norm(yb(4:6))), norm_2(r) / E.radius(b)}];
        lbg = [lbg; 0; 1 + settings.min_altitude(e) / E.radius(b)];
        ubg = [ubg; 0; settings.max_altitude(e) / E.radius(b) + 1];
    end
end
[Pj, Vj] = body_taylor(W, m, 7, tau(ne) * day + h_ref(m));
r = Y(1:3, n) - Pj;
v = Y(4:6, n) - Vj;
rj = settings.jupiter_periapsis * 71492;
vinf2_j = v.' * v - 2 * E.mu(7) / norm_2(r);
ecc_j = 1 + norm_2(r) * vinf2_j / E.mu(7);
p_hat = r / norm_2(r);
q_hat = v / norm_2(v);
incoming = p_hat / ecc_j + sqrt(1 - 1 / ecc_j^2) * q_hat;
jupiter_pole = [-0.0146; -0.0357; 0.9993];
g = [g, {norm_2(r) / rj - 1, r.' * v / (rj * 17), jupiter_pole.' * cross(cross(p_hat, q_hat), incoming)}];
lbg = [lbg; 0; 0; 0];
ubg = [ubg; 0; 0; 0];
arrival_speed = norm_2(v);
if ~isempty(ref.perihelion_node)
    for j = ref.perihelion_node
        r = Y(1:3, j);
        v = Y(4:6, j);
        H = cross(r, v);
        mu = E.mu(1);
        ev_vec = cross(v, H) / mu - r / norm_2(r);
        g = [g, {(H.' * H) / mu / (1 + norm_2(ev_vec)) / 149597870.7}];
        lbg = [lbg; settings.perihelion_min];
        ubg = [ubg; Inf];
    end
end
cost = MX(0);
for e = find(is_dsm)
    cost = cost + sqrt(D(:, e).' * D(:, e) + settings.smoothing^2);
end
cost = cost + settings.joi_weight * arrival_speed;
z = [X(:); tau; D(:)];
lbtau = -settings.epoch_trust(:);
ubtau = settings.epoch_trust(:);
if settings.fix_launch
    lbtau(1) = 0;
    ubtau(1) = 0;
end
Dlim = 3 * double(repmat(is_dsm, 3, 1));
lbx = [-Inf(6 * n, 1); lbtau; -Dlim(:)];
ubx = [Inf(6 * n, 1); ubtau; Dlim(:)];
x0 = [zeros(6 * n, 1); zeros(ne, 1); ref.dv(:)];
o = struct;
o.ipopt.max_iter = settings.max_iter;
o.ipopt.tol = settings.tol;
o.ipopt.constr_viol_tol = 3e-6;
o.ipopt.acceptable_tol = 1e-7;
o.ipopt.acceptable_constr_viol_tol = 1e-9;
o.ipopt.mu_strategy = 'monotone';
o.ipopt.mu_init = settings.mu_init;
o.ipopt.bound_push = 1e-6;
o.ipopt.bound_frac = 1e-6;
o.ipopt.print_level = settings.print_level;
o.ipopt.linear_solver = 'mumps';
o.ipopt.nlp_scaling_method = 'none';
o.print_time = false;
o.expand = false;
gall = vertcat(g{:});
if settings.warm_start
    linear = Function('linear', {z}, {gradient(cost, z), jacobian(gall, z), gall});
    [g0, J0, c0] = linear(x0);
    g0 = full(g0);
    J0 = sparse(J0);
    c0 = full(c0);
    active = (lbg == ubg) | abs(c0 - lbg) < 1e-6 | abs(c0 - ubg) < 1e-6;
    free = lbx < ubx;
    weight = [ones(6 * n, 1); ones(ne, 1); ones(3 * ne, 1)];
    At = (weight(free) .* J0(active, free).');
    [Q, R, P] = qr(At, -(weight(free) .* g0(free)), 'vector');
    lam = zeros(size(At, 2), 1);
    k = nnz(abs(diag(R)) > 1e-12 * abs(R(1, 1)));
    lam(P(1:k)) = R(1:k, 1:k) \ Q(1:k);
    lam0 = zeros(numel(lbg), 1);
    lam0(active) = lam;
    residual = g0 + J0.' * lam0;
    out.initial_stationarity = norm(residual(free), Inf);
    [out.initial_infeasibility, worst] = max(max(lbg - c0, c0 - ubg));
    out.worst_constraint = worst;
    out.worst_node = min(m, ceil(worst / 6));
    o.ipopt.accept_every_trial_step = 'yes';
    o.ipopt.warm_start_init_point = 'yes';
    o.ipopt.warm_start_bound_push = 1e-10;
    o.ipopt.warm_start_bound_frac = 1e-10;
    o.ipopt.warm_start_slack_bound_push = 1e-10;
    o.ipopt.warm_start_slack_bound_frac = 1e-10;
    o.ipopt.warm_start_mult_bound_push = 1e-10;
    o.ipopt.mu_init = 1e-9;
    solver = nlpsol('solver', 'ipopt', struct('x', z, 'f', cost, 'g', gall), o);
    sol = solver('x0', x0, 'lbx', lbx, 'ubx', ubx, 'lbg', lbg, 'ubg', ubg, 'lam_g0', lam0, 'lam_x0', -residual .* ~free);
else
    solver = nlpsol('solver', 'ipopt', struct('x', z, 'f', cost, 'g', gall), o);
    sol = solver('x0', x0, 'lbx', lbx, 'ubx', ubx, 'lbg', lbg, 'ubg', ubg);
end
stats = solver.stats();
x = full(sol.x);
out.status = stats.return_status;
out.iterations = stats.iter_count;
Xs = reshape(x(1:6 * n), 6, n);
out.tau = x(6 * n + (1:ne));
out.dv = reshape(x(6 * n + ne + 1:end), 3, ne);
out.t = ref.t + (A1 * out.tau * day).';
out.Y = ref.Y + Xs .* S;
out.cost = full(sol.f);
out.multipliers = full(sol.lam_g);
out.events = ev;
out.event_node = node;
out.perihelion_node = ref.perihelion_node;
gv = full(sol.g);
out.max_defect_km = max(max(abs(reshape(gv(1:6 * m), 6, m) .* S(:, 2:n)), [], 2));
out.total_dv = sum(sqrt(sum(out.dv.^2, 1)));
for e = 1:ne
    out.events(e).t = out.t(node(e));
end
end

function [P, V] = body_taylor(W, j, b, delta)
w = W((b - 2) * 12 + (1:12), j);
P = w(1:3) + delta * (w(4:6) + delta * (w(7:9) / 2 + delta * w(10:12) / 6));
V = w(4:6) + delta * (w(7:9) + delta * w(10:12) / 2);
end
