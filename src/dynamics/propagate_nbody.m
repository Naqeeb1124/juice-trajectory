function [tf, y, steps, event_t, event_y] = propagate_nbody(t0, y0, t1, center, options, rtol, atol, event_body)
[A, B, C, E3, E5] = dop853_tableau();
n = numel(y0);
partials = n > 6;
y = y0;
t = t0;
K = zeros(n, 13);
f = derivative(t, y, center, options, partials);
direction = sign(t1 - t0);
h = initial_step(t, y, f, center, t1, direction);
steps = 0;
attempts = 0;
event_t = NaN;
event_y = zeros(n, 1);
scale_floor = zeros(n, 1);
for i = 1:n
    if i <= 3
        scale_floor(i) = atol;
    elseif i <= 6
        scale_floor(i) = atol * 1e-6;
    else
        scale_floor(i) = 1e30;
    end
end
g0 = event_function(t, y, center, event_body);
while (t1 - t) * direction > 0 && attempts < 20000
    attempts = attempts + 1;
    if abs(h) > abs(t1 - t)
        h = t1 - t;
    end
    K(:, 1) = f;
    for s = 2:12
        dy = zeros(n, 1);
        for j = 1:s - 1
            if A(s, j) ~= 0
                dy = dy + A(s, j) * K(:, j);
            end
        end
        K(:, s) = derivative(t + C(s) * h, y + h * dy, center, options, partials);
    end
    yn = y;
    for j = 1:12
        if B(j) ~= 0
            yn = yn + h * B(j) * K(:, j);
        end
    end
    fn = derivative(t + h, yn, center, options, partials);
    K(:, 13) = fn;
    e3 = 0;
    e5 = 0;
    for i = 1:6
        sc = scale_floor(i) + rtol * max(abs(y(i)), abs(yn(i)));
        a = 0;
        b = 0;
        for j = 1:13
            a = a + E3(j) * K(i, j);
            b = b + E5(j) * K(i, j);
        end
        e3 = e3 + (a / sc)^2;
        e5 = e5 + (b / sc)^2;
    end
    if e5 == 0 && e3 == 0
        err = 0;
    else
        err = abs(h) * e5 / sqrt((e5 + 0.01 * e3) * 6);
    end
    if isnan(err)
        y = nan(n, 1);
        break
    end
    if err < 1
        steps = steps + 1;
        g1 = event_function(t + h, yn, center, event_body);
        if event_body > 0 && g0 < 0 && g1 >= 0 && isnan(event_t)
            [event_t, event_y] = locate_event(t, y, h, center, options, event_body, partials);
        end
        t = t + h;
        y = yn;
        f = fn;
        g0 = g1;
        factor = 5;
        if err > 0
            factor = min(5, 0.9 * err^(-1 / 8));
        end
        h = h * factor;
    else
        h = h * max(0.2, 0.9 * err^(-1 / 8));
    end
end
tf = t;
end

function f = derivative(t, y, center, options, partials)
n = numel(y);
f = zeros(n, 1);
[a, dadr, dadv, dadb] = nbody_acceleration(t, y(1:3), y(4:6), center, options, partials);
f(1:3) = y(4:6);
f(4:6) = a;
if partials
    Phi = reshape(y(7:48), 6, 7);
    dPhi = zeros(6, 7);
    dPhi(1:3, :) = Phi(4:6, :);
    dPhi(4:6, :) = dadr * Phi(1:3, :) + dadv * Phi(4:6, :);
    dPhi(4:6, 7) = dPhi(4:6, 7) + dadb;
    f(7:48) = dPhi(:);
end
end

function h = initial_step(t, y, f, center, t1, direction)
E = coder.load('ephemeris.mat', 'mu');
[rc, ~] = ephemeris(t, center);
omega = 0;
for b = 1:10
    p = ephemeris(t, b);
    d = y(1:3) - (p - rc);
    omega = max(omega, sqrt(E.mu(b) / norm(d)^3));
end
h = direction * min(abs(t1 - t), 0.05 / omega);
end

function g = event_function(t, y, center, body)
g = 0;
if body > 0
    [rb, vb] = ephemeris(t, body);
    [rc, vc] = ephemeris(t, center);
    g = dot(y(1:3) - (rb - rc), y(4:6) - (vb - vc));
end
end

function [te, ye] = locate_event(t, y, h, center, options, body, partials)
lo = 0;
hi = h;
gl = event_function(t, y, center, body);
yh = single_step(t, y, h, center, options, partials);
gh = event_function(t + h, yh, center, body);
te = t + h;
ye = yh;
for k = 1:60
    s = hi - gh * (hi - lo) / (gh - gl);
    if mod(k, 3) == 0 || ~(abs(s) > abs(lo) && abs(s) < abs(hi))
        s = 0.5 * (lo + hi);
    end
    ys = single_step(t, y, s, center, options, partials);
    g = event_function(t + s, ys, center, body);
    te = t + s;
    ye = ys;
    if abs(hi - lo) < 1e-7 || g == 0
        break
    end
    if g < 0
        lo = s;
        gl = g;
    else
        hi = s;
        gh = g;
    end
end
end

function yn = single_step(t, y, h, center, options, partials)
[A, B, C] = dop853_tableau();
n = numel(y);
K = zeros(n, 12);
for s = 1:12
    dy = zeros(n, 1);
    for j = 1:s - 1
        dy = dy + A(s, j) * K(:, j);
    end
    K(:, s) = derivative(t + C(s) * h, y + h * dy, center, options, partials);
end
yn = y;
for j = 1:12
    yn = yn + h * B(j) * K(:, j);
end
end
