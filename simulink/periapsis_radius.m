function [radius, slope] = periapsis_radius(y, mu)
r = y(1:3);
v = y(4:6);
R = norm(r);
h = cross(r, v);
e = cross(v, h) / mu - r / R;
size_e = norm(e);
radius = dot(h, h) / (mu * (1 + size_e));
p = e / size_e;
h_r = cross(v, h);
h_v = cross(h, r);
e_r = (dot(v, v) * p - dot(p, v) * v) / mu - p / R + dot(p, r) * r / R^3;
e_v = (2 * dot(p, r) * v - dot(r, v) * p - dot(p, v) * r) / mu;
slope = [2 * h_r / (mu * (1 + size_e)) - radius / (1 + size_e) * e_r; ...
    2 * h_v / (mu * (1 + size_e)) - radius / (1 + size_e) * e_v].';
end
