function [r, v, up] = station_state(et, station)
longitude = [-4.37 116.18 -69.4] * pi / 180;
latitude = [40.45 -31.03 -35.8] * pi / 180;
rate = 2 * pi * 1.00273781191135448 / 86400;
radius = 6378.1366;
days = (et - 69.184) / 86400;
angle = 2 * pi * mod(0.7790572732640 + 1.00273781191135448 * days, 1);
a = angle + longitude(station);
q = radius * [cos(latitude(station)) * cos(a); cos(latitude(station)) * sin(a); sin(latitude(station))];
w = rate * [-q(2); q(1); 0];
c = 0.917482062069182;
s = 0.397777155931914;
R = [1 0 0; 0 c s; 0 -s c];
r = R * q;
v = R * w;
up = r / radius;
end
