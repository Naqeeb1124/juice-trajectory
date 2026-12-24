function [res, J, aux] = match_residuals(x, q, which)
day = 86400;
nl = numel(q.legs);
if nargin < 3
    which = 1:nl;
end
res = zeros(6 * nl, 1);
J = zeros(6 * nl, numel(x));
aux.mid = zeros(6, nl);
aux.mid_jacobian = cell(1, nl);
for k = which
    leg = q.legs{k};
    [yf, Jf] = forward_chain(x, q, leg);
    e = leg.target;
    [t, y, dydp] = event_with_partials(x, q, e);
    [yb, Phi, f0] = split_propagation(t, y, q.ev(e).body, leg.t_mid, q.settings.options);
    Jb = zeros(6, numel(x));
    id = q.index{e};
    Jb(:, id(1)) = -Phi * f0 * day;
    Jb(:, id(2:end)) = Phi * dydp;
    rows = 6 * (k - 1) + (1:6);
    res(rows) = yf - yb;
    J(rows, :) = Jf - Jb;
    aux.mid(:, k) = yf;
    aux.mid_jacobian{k} = Jf;
end
end

function [y, J] = forward_chain(x, q, leg)
day = 86400;
J = zeros(6, numel(x));
chain = leg.chain;
[t, y, dydp] = event_with_partials(x, q, chain(1));
id = q.index{chain(1)};
if numel(chain) > 1
    t_next = q.t_ref(chain(2)) + x(q.index{chain(2)}(1)) * day;
else
    t_next = leg.t_mid;
end
[y, Phi, f0] = split_propagation(t, y, q.ev(chain(1)).body, t_next, q.settings.options);
J(:, id(1)) = -Phi * f0 * day;
J(:, id(2:end)) = Phi * dydp;
for c = 2:numel(chain)
    id = q.index{chain(c)};
    t = t_next;
    f_minus = rate(t, y, q.settings.options);
    [y, M, N, bt] = apply_manoeuvre(t, y, x(id(2:4)), chain(c), q);
    f_plus = rate(t, y, q.settings.options);
    if c < numel(chain)
        t_next = q.t_ref(chain(c + 1)) + x(q.index{chain(c + 1)}(1)) * day;
    else
        t_next = leg.t_mid;
    end
    [y, Phi] = split_propagation(t, y, 1, t_next, q.settings.options);
    J = Phi * M * J;
    J(:, id(1)) = J(:, id(1)) + Phi * (M * f_minus + bt - f_plus) * day;
    J(:, id(2:4)) = J(:, id(2:4)) + Phi * N;
end
end

function [y_after, M, N, bt] = apply_manoeuvre(t, y, dv, e, q)
if ~q.settings.finite_burns
    y_after = y;
    y_after(4:6) = y(4:6) + dv;
    M = eye(6);
    N = [zeros(3); eye(3)];
    bt = zeros(6, 1);
    return
end
engine = q.settings.engine;
engine.mass = q.settings.burn_mass(e);
rate_e = q.settings.burn_rate(:, e);
o = q.settings.options;
y_after = burn_map(t, y, dv, rate_e, engine, o);
M = zeros(6);
N = zeros(6, 3);
for k = 1:6
    h = 100;
    if k > 3
        h = 1e-4;
    end
    d = zeros(6, 1);
    d(k) = h;
    M(:, k) = (burn_map(t, y + d, dv, rate_e, engine, o) - burn_map(t, y - d, dv, rate_e, engine, o)) / (2 * h);
end
for k = 1:3
    d = zeros(3, 1);
    d(k) = 1e-4;
    N(:, k) = (burn_map(t, y, dv + d, rate_e, engine, o) - burn_map(t, y, dv - d, rate_e, engine, o)) / 2e-4;
end
bt = (burn_map(t + 100, y, dv, rate_e, engine, o) - burn_map(t - 100, y, dv, rate_e, engine, o)) / 200;
end

function f = rate(t, y, options)
f = [y(4:6); nbody_acceleration_mex(t, y(1:3), y(4:6), 1, options, false)];
end

function [t, y, dydp] = event_with_partials(x, q, e)
id = q.index{e};
t = q.t_ref(e) + x(id(1)) * 86400;
p = x(id(2:end));
kind = q.ev(e).type;
body = q.ev(e).body;
extra = q.fixed_dir(:, e);
y = event_state(kind, [p; extra], body, q.settings);
m = numel(p);
dydp = zeros(6, m);
for k = 1:m
    h = 1e-6;
    d = zeros(m, 1);
    d(k) = h;
    a = event_state(kind, [p + d; extra], body, q.settings);
    b = event_state(kind, [p - d; extra], body, q.settings);
    dydp(:, k) = (a - b) / (2 * h);
end
end
