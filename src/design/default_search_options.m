function o = default_search_options(sequence)
day = 86400;
o.first_epochs = cspice_str2et('2023-06-01T00:00:00'):4 * day:cspice_str2et('2025-12-31T00:00:00');
o.latest_arrival = cspice_str2et('2033-12-31T00:00:00');
o.first_step = 4;
o.step = 6;
o.max_first_vinf = 3.8;
o.max_arrival_vinf = 7.0;
o.tolerance = 0.15;
o.min_altitude = 300 * ones(1, 10);
n = numel(sequence) - 1;
o.tof_limits = zeros(2, n);
o.max_revs = zeros(1, n);
for k = 1:n
    pair = sequence(k:k + 1);
    if pair(2) == 7
        o.tof_limits(:, k) = [500; 1500];
        o.max_revs(k) = 0;
    elseif pair(1) == pair(2)
        o.tof_limits(:, k) = [150; 1200];
        o.max_revs(k) = 3;
    else
        o.tof_limits(:, k) = [60; 800];
        o.max_revs(k) = 2;
    end
end
end
