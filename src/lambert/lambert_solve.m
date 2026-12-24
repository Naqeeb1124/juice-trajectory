function [v1, v2, ok, info] = lambert_solve(r1, r2, tof, mu, N, branch, plane_normal)
v1 = nan(3, 1);
v2 = nan(3, 1);
ok = false;
R1 = norm(r1);
R2 = norm(r2);
i1 = r1 / R1;
i2 = r2 / R2;
h = cross(i1, i2);
sin_angle = norm(h);
info = struct('N', N, 'branch', branch, 'angle_deg', NaN, 'x', NaN, 'a', NaN, 'singular', false);
if sin_angle < 1e-8
    info.singular = true;
    if nargin < 7 || isempty(plane_normal)
        return
    end
    n = plane_normal - dot(plane_normal, i1) * i1;
    n = n / norm(n);
else
    n = h / sin_angle;
end
angle = atan2(sin_angle, dot(i1, i2));
if n(3) < 0
    n = -n;
    angle = 2 * pi - angle;
end
info.angle_deg = angle * 180 / pi;
if tof <= 0
    return
end
chord = norm(r2 - r1);
s = 0.5 * (R1 + R2 + chord);
lambda = sqrt(max(0, R1 * R2) ) * cos(angle / 2) / s;
T = sqrt(2 * mu / s^3) * tof;
[x, found] = solve_for_x(T, lambda, N, branch);
if ~found
    return
end
y = sqrt(1 - lambda^2 * (1 - x^2));
gamma = sqrt(mu * s / 2);
rho = (R1 - R2) / chord;
sigma = 2 * sqrt(R1 * R2) * sin(angle / 2) / chord;
vr1 = gamma * ((lambda * y - x) - rho * (lambda * y + x)) / R1;
vr2 = -gamma * ((lambda * y - x) + rho * (lambda * y + x)) / R2;
vt = gamma * abs(sigma) * (y + lambda * x);
t1 = cross(n, i1);
t2 = cross(n, i2);
v1 = vr1 * i1 + vt / R1 * t1;
v2 = vr2 * i2 + vt / R2 * t2;
info.x = x;
info.a = s / 2 / (1 - x^2);
ok = true;
end

function [x, found] = solve_for_x(T, lambda, N, branch)
found = false;
x = NaN;
if N == 0
    T0 = acos(lambda) + lambda * sqrt(1 - lambda^2);
    T1 = 2 / 3 * (1 - lambda^3);
    if T >= T0
        x = (T0 / T)^(2 / 3) - 1;
    elseif T <= T1
        x = 2.5 * T1 * (T1 - T) / (T * (1 - lambda^5)) + 1;
    else
        x = (T / T0)^(log(2) / log(T1 / T0)) - 1;
    end
    lo = -1;
    hi = Inf;
    slope = -1;
else
    [x_min, T_min] = lambert_minimum_time(lambda, N);
    if T < T_min
        return
    end
    if branch == 1
        q = ((N * pi + pi) / (8 * T))^(2 / 3);
        lo = -1;
        hi = x_min;
        slope = -1;
    else
        q = (8 * T / (N * pi))^(2 / 3);
        lo = x_min;
        hi = 1;
        slope = 1;
    end
    x = (q - 1) / (q + 1);
    if ~(x > lo && x < hi)
        x = 0.5 * (lo + hi);
    end
end
for k = 1:80
    [Tk, d1, d2, d3] = lambert_time(x, lambda, N);
    f = Tk - T;
    if f * slope < 0
        lo = x;
    else
        hi = x;
    end
    if isnan(d2)
        step = f / d1;
    else
        step = f * (d1^2 - f * d2 / 2) / (d1 * (d1^2 - f * d2) + d3 * f^2 / 6);
    end
    xn = x - step;
    if ~(xn > lo && xn < hi)
        if isinf(hi)
            xn = 2 * abs(x) + 1;
        else
            xn = 0.5 * (lo + hi);
        end
    end
    if abs(xn - x) < 1e-15 * max(1, abs(x))
        x = xn;
        found = true;
        return
    end
    dx = abs(xn - x);
    x = xn;
end
found = dx < 1e-11 * max(1, abs(x));
end
