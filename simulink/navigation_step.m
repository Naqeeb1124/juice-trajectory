function [x, S, tx, updated] = navigation_step(et, z, station, valid, bodies, rates, x, S, tx, burn_end, burn_centre, burn_dv, burn_pending, flight)
updated = false;
if burn_pending && et >= burn_end
    [x, S] = filter_propagate(x, S, tx, burn_centre, flight.force_options, flight.process_noise);
    [along, across] = execution_sigmas(norm(burn_dv), flight.execution);
    [x, S] = filter_manoeuvre(x, S, burn_dv, along, across, along * (burn_end - burn_centre));
    [x, S] = filter_propagate(x, S, burn_centre, et, flight.force_options, flight.process_noise);
    tx = et;
    updated = true;
end
if valid
    [x, S] = filter_propagate(x, S, tx, et, flight.force_options, flight.process_noise);
    tx = et;
    [range, ~, H] = tracking_geometry(x(1:6), et, station, bodies, rates);
    h = [H(1, :) zeros(1, 4)];
    sigma = flight.range_weight;
    expected = sqrt(sum((h * S).^2) + sigma^2);
    if abs(z(1) - range) < 8 * expected
        [x, S] = filter_update(x, S, z(1), range, h, sigma);
    end
    [~, rate, H] = tracking_geometry(x(1:6), et, station, bodies, rates);
    h = [H(2, :) zeros(1, 4)];
    expected = sqrt(sum((h * S).^2) + flight.rate_noise^2);
    if abs(z(2) - rate) < 8 * expected
        [x, S] = filter_update(x, S, z(2), rate, h, flight.rate_noise);
    end
    updated = true;
end
end
