function [range, rate, partials, visible] = tracking_geometry(y, et, station, bodies, rates)
[rs, vs, up] = station_state(et, station);
earth = bodies(:, 4) - bodies(:, 1);
earth_rate = rates(:, 4) - rates(:, 1);
d = y(1:3) - earth - rs;
w = y(4:6) - earth_rate - vs;
range = norm(d);
u = d / range;
rate = dot(u, w);
partials = zeros(2, 6);
partials(1, 1:3) = u.';
partials(2, 1:3) = ((w - rate * u) / range).';
partials(2, 4:6) = u.';
elevation = asin(dot(u, up)) * 180 / pi;
to_sun = -earth / norm(earth);
separation = acos(max(-1, min(1, dot(u, to_sun)))) * 180 / pi;
behind = range > norm(earth);
visible = elevation >= 10 && ~(separation < 5 && behind);
end
