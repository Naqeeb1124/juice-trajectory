function [z, station, valid] = tracking_step(et, y, bodies, rates, phase_campaign, burning, noise, bias, flight)
z = zeros(2, 1);
station = 0;
valid = false;
if burning
    return
end
day = floor((et - flight.epoch) / 86400);
stations = 3;
if phase_campaign
    stations = [3 1 2];
elseif mod(day, 2) ~= 0
    return
end
best = -1;
for k = 1:numel(stations)
    [range, rate, ~, visible] = tracking_geometry(y, et, stations(k), bodies, rates);
    if visible
        [~, ~, up] = station_state(et, stations(k));
        d = y(1:3) - (bodies(:, 4) - bodies(:, 1));
        height = dot(d / norm(d), up);
        if height > best
            best = height;
            station = stations(k);
            z = [range + flight.range_noise * noise(1) + flight.range_bias * bias; rate + flight.rate_noise * noise(2)];
            valid = true;
        end
    end
end
end
