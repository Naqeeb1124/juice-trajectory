function y = periapsis_state(vinf_in, vinf_out, rp, mu)
s = 0.5 * (norm(vinf_in) + norm(vinf_out));
i1 = vinf_in / norm(vinf_in);
i2 = vinf_out / norm(vinf_out);
r = (i1 - i2) / norm(i1 - i2);
v = (i1 + i2) / norm(i1 + i2);
y = [rp * r; sqrt(s^2 + 2 * mu / rp) * v];
end
