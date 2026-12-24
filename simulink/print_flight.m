function print_flight(name, r)
names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter'};
fprintf('%s: total delta-v %.3f m/s, run time %.0f s\n', name, 1e3 * r.total_dv, r.wall_time);
for e = r.encounter
    if isnan(e.time)
        fprintf('  %-8s missed: %.4e km away at the planned time\n', names{e.body}, e.distance_at_plan);
    else
        fprintf('  %-8s %s altitude %11.2f km time error %9.2f s B-plane error %s km\n', names{e.body}, cspice_et2utc(e.time, 'C', 0), e.altitude, e.time_error, mat2str(e.bplane_error(1:2).', 4));
    end
end
kept = r.burns(vecnorm(r.burns(:, 3:5), 2, 2) > 0 | r.burns(:, 10) == 0, :);
for k = 1:size(kept, 1)
    fprintf('  burn slot %2.0f %9.4f m/s predicted miss %s converged %d\n', kept(k, 2), 1e3 * norm(kept(k, 3:5)), mat2str(kept(k, 7:9), 3), kept(k, 10));
end
end
