function v = hyperbola_asymptotes(y, mu, which)
r = y(1:3);
w = y(4:6);
h = cross(r, w);
e = cross(w, h) / mu - r / norm(r);
ecc = norm(e);
s = sqrt(dot(w, w) - 2 * mu / norm(r));
p = e / ecc;
q = cross(h, p) / norm(h);
c = -1 / ecc;
z = sqrt(1 - c^2);
if which == 2
    v = s * (c * p + z * q);
else
    v = s * (-c * p + z * q);
end
end
