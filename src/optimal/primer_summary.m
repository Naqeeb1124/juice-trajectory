function [peak, t_peak, direction] = primer_summary(sol, h)
for d = h.dsm
    fprintf('  primer at %s magnitude %.8f angle %.1e deg slope %.1e per day\n', cspice_et2utc(d.t, 'C', 0), d.magnitude, d.angle_deg, d.slope_per_day);
end
allowed = true(size(h.t));
for e = 1:numel(sol.events)
    dt = (h.t - sol.events(e).t) / 86400;
    if ~strcmp(sol.events(e).type, 'dsm')
        allowed = allowed & ~(dt > -3 & dt < 7);
    end
end
[peak, j] = max(h.magnitude .* allowed);
t_peak = h.t(j);
direction = h.p(:, j);
fprintf('  largest primer outside operational exclusion %.5f at %s\n', peak, cspice_et2utc(t_peak, 'C', 0));
end
