function describe_design(s)
nb = numel(s.p.sequence);
letters = 'SHVELMJ';
d = cellstr(cspice_et2utc(s.q.epochs, 'C', 0));
d = cellfun(@(x) x(1:11), d, 'UniformOutput', false);
fprintf('%s dv %6.1f m/s joi %6.1f | %s | N1 %s b1 %s lega %d | vL %.2f dec %.1f varr %.2f q %.3f | alt %s', ...
    letters(s.p.sequence), 1e3 * s.total_dv, 1e3 * s.joi, strjoin(d', ' '), sprintf('%d', s.p.revs(1:s.p.dsm_count(1) + 1, 1)), ...
    sprintf('%d', s.p.branch(1:s.p.dsm_count(1) + 1, 1)), s.p.lega, norm(s.launch_vinf), s.launch_declination, ...
    norm(s.arrival_vinf), s.perihelion, mat2str(round(s.altitude(2:nb - 1))));
if s.p.lega
    fprintf(' moon %.0f km %s', s.lega.moon_altitude, cspice_et2utc(s.lega.t_moon, 'C', 0));
end
fprintf(' night %d hits %d\n', s.p.night, s.hits);
end
