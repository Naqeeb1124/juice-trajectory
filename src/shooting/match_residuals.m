function [res, J, aux] = match_residuals(x, q)
day = 86400;
nl = numel(q.legs);
res = zeros(6 * nl, 1);
J = zeros(6 * nl, numel(x));
aux.mid = zeros(6, nl);
aux.mid_jacobian = cell(1, nl);
for k = 1:nl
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
    y(4:6) = y(4:6) + x(id(2:4));
    f_plus = rate(t, y, q.settings.options);
    if c < numel(chain)
        t_next = q.t_ref(chain(c + 1)) + x(q.index{chain(c + 1)}(1)) * day;
    else
        t_next = leg.t_mid;
    end
    [y, Phi] = split_propagation(t, y, 1, t_next, q.settings.options);
    J = Phi * J;
    J(:, id(1)) = J(:, id(1)) + Phi * (f_minus - f_plus) * day;
    J(:, id(2:4)) = J(:, id(2:4)) + Phi(:, 4:6);
end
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
