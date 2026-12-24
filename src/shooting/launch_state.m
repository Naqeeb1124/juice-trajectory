function y = launch_state(vinf, altitude)
E = load('ephemeris.mat', 'mu', 'radius');
mu = E.mu(4);
rp = E.radius(4) + altitude;
s = norm(vinf);
e = 1 + rp * s^2 / mu;
c = -1 / e;
i_s = vinf / s;
pole = [0; 0.397777155931914; 0.917482062069182];
east_normal = pole - dot(pole, i_s) * i_s;
n = east_normal / norm(east_normal);
q = cross(n, i_s);
p = c * i_s - sqrt(1 - c^2) * q;
w = cross(n, p);
y = [rp * p; sqrt(s^2 + 2 * mu / rp) * w];
end
