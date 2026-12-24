function g = flyby_geometry(vinf_in, vinf_out, mu, radius)
vi = norm(vinf_in);
vo = norm(vinf_out);
g.vinf_in = vi;
g.vinf_out = vo;
g.mismatch = vo - vi;
g.turn = atan2(norm(cross(vinf_in, vinf_out)), dot(vinf_in, vinf_out));
v2 = vi * vo;
g.periapsis = mu / v2 * (1 / sin(g.turn / 2) - 1);
g.altitude = g.periapsis - radius;
end
