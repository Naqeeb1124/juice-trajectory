function F = shooting_step(options)
import casadi.*
E = load('ephemeris.mat', 'mu');
[A, B, C] = dop853_tableau();
AU = 149597870.7;
c_light = 299792.458;
J2 = 1.08262668e-3;
R_earth = 6378.1366;
pole = [0; 0.397777155931914; 0.917482062069182];
srp = options(1) * 1361 / (c_light * 1e3) * 1e-3 * AU^2;
y = SX.sym('y', 6);
t0 = SX.sym('t0');
h = SX.sym('h');
W = SX.sym('W', 12 * 9 * 12 + 12);
j2_on = SX.sym('j2_on');
offset = W(12 * 9 * 12 + (1:12));
K = cell(1, 12);
for s = 1:12
    ys = y;
    for j = 1:s - 1
        if A(s, j) ~= 0
            ys = ys + h * A(s, j) * K{j};
        end
    end
    delta = t0 + C(s) * h - offset(s);
    r = ys(1:3);
    v = ys(4:6);
    n = sqrt(r.' * r);
    acc = -(E.mu(1) - srp) * r / n^3;
    if options(3) ~= 0
        k = E.mu(1) / (c_light^2 * n^3);
        acc = acc + k * ((4 * E.mu(1) / n - v.' * v) * r + 4 * (r.' * v) * v);
    end
    for b = 2:10
        i = (s - 1) * 9 * 12 + (b - 2) * 12;
        P = W(i + (1:3)) + delta * (W(i + (4:6)) + delta * (W(i + (7:9)) / 2 + delta * W(i + (10:12)) / 6));
        d = r - P;
        nd = sqrt(d.' * d);
        np = sqrt(P.' * P);
        acc = acc - E.mu(b) * (d / nd^3 + P / np^3);
        if b == 4 && options(4) ~= 0
            z = d.' * pole;
            q = 1.5 * J2 * E.mu(4) * R_earth^2 * j2_on;
            acc = acc + q * ((5 * z^2 / nd^7 - 1 / nd^5) * d - 2 * z / nd^5 * pole);
        end
    end
    K{s} = [v; acc];
end
yn = y;
for s = 1:12
    if B(s) ~= 0
        yn = yn + h * B(s) * K{s};
    end
end
F = Function('step', {y, t0, h, W, j2_on}, {yn});
end
