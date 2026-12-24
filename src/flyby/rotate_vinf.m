function u_out = rotate_vinf(u, mu, rp, beta)
s = norm(u);
half = asin(1 / (1 + rp * s^2 / mu));
turn = 2 * half;
i_s = u / s;
k = [0; 0; 1];
t = cross(i_s, k);
t = t / norm(t);
n = cross(i_s, t);
u_out = s * (cos(turn) * i_s + sin(turn) * (cos(beta) * t + sin(beta) * n));
end
