function [r, v] = kepler_propagate(r0, v0, dt, mu)
R0 = norm(r0);
sigma0 = dot(r0, v0) / sqrt(mu);
alpha = 2 / R0 - dot(v0, v0) / mu;
if alpha > 0
    chi = sqrt(mu) * dt * alpha;
    period = 2 * pi / (sqrt(mu) * alpha^1.5);
    revs = fix(dt / period);
    dt = dt - revs * period;
    chi = sqrt(mu) * dt * alpha;
else
    chi = sign(dt) * sqrt(mu) * abs(dt) / R0;
end
lo = -Inf;
hi = Inf;
for k = 1:200
    z = alpha * chi^2;
    [C, S] = stumpff(z);
    f = sigma0 * chi^2 * C + (1 - alpha * R0) * chi^3 * S + R0 * chi - sqrt(mu) * dt;
    fp = sigma0 * chi * (1 - z * S) + (1 - alpha * R0) * chi^2 * C + R0;
    if f > 0
        hi = min(hi, chi);
    else
        lo = max(lo, chi);
    end
    next = chi - f / fp;
    if ~(next >= lo && next <= hi)
        if isinf(lo) || isinf(hi)
            next = chi - sign(f) * max(abs(chi), 1);
        else
            next = 0.5 * (lo + hi);
        end
    end
    if abs(next - chi) <= 1e-15 * max(1, abs(chi))
        chi = next;
        break
    end
    chi = next;
end
z = alpha * chi^2;
[C, S] = stumpff(z);
f = 1 - chi^2 / R0 * C;
g = dt - chi^3 / sqrt(mu) * S;
r = f * r0 + g * v0;
R = norm(r);
gd = 1 - chi^2 / R * C;
fd = sqrt(mu) / (R * R0) * chi * (z * S - 1);
v = fd * r0 + gd * v0;
end

function [C, S] = stumpff(z)
if z > 1e-3
    q = sqrt(z);
    C = (1 - cos(q)) / z;
    S = (q - sin(q)) / q^3;
elseif z < -1e-3
    q = sqrt(-z);
    C = (cosh(q) - 1) / (-z);
    S = (sinh(q) - q) / q^3;
else
    C = 1 / 2 - z / 24 + z^2 / 720 - z^3 / 40320;
    S = 1 / 6 - z / 120 + z^2 / 5040 - z^3 / 362880;
end
end
