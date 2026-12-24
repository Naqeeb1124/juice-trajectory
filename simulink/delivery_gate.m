function g = delivery_gate(encounters, flight)
target = [1 0 2 3 4];
names = {'Moon 2024', 'Earth 2024', 'Venus 2025', 'Earth 2026', 'Earth 2029'};
n = numel(target);
planned = zeros(1, n);
limit = zeros(1, n);
for e = 1:n
    if target(e) == 0
        planned(e) = flight.target_periapsis(2, 1) - flight.radius(4);
        limit(e) = flight.radial_limit(2, 1);
    else
        planned(e) = flight.target_periapsis(1, target(e)) - flight.radius(flight.target_body(target(e)));
        limit(e) = flight.radial_limit(1, target(e));
    end
end
altitude = cell2mat(cellfun(@(q) [q(1:n).altitude], encounters(:), 'UniformOutput', false));
offset = abs(altitude - planned);
offset(isnan(altitude) | altitude < 0) = Inf;
spread = prctile(offset, 99, 1);
g = struct('name', names, 'planned', num2cell(planned), 'limit', num2cell(limit), 'median', num2cell(median(offset, 1)), 'spread', num2cell(spread), ...
    'lowest', num2cell(min(altitude, [], 1)), 'passed', num2cell(spread <= limit));
end
