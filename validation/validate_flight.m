function validate_flight()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
load_kernels();
[truth, flown] = flown_encounters();
E = load('ephemeris.mat', 'mu', 'radius');
flight = make_flight_plan();
names = {'Moon 2024', 'Earth 2024', 'Venus 2025', 'Earth 2026', 'Earth 2029'};
last = cspice_str2et('2031-07-18T00:00:00');
for mode = {'nominal', 'closed'}
    S = load(fullfile(root, 'build', ['flight_' mode{1} '.mat']));
    r = S.r;
    fprintf('Simulink flight %s: delta-v %.1f m/s, Jupiter %s\n', mode{1}, 1e3 * r.total_dv, cspice_et2utc(r.encounter(6).time, 'C', 0));
    table_rows = zeros(5, 4);
    for k = 1:5
        [~, j] = min(abs(flight.epoch + r.flyby(:, 1) - r.encounter(k).time));
        t = flight.epoch + r.flyby(j, 1);
        [rb, vb] = ephemeris_mex(t, truth(k).body);
        [rs, vs] = ephemeris_mex(t, 1);
        y = r.flyby(j, 2:7).' - [rb - rs; vb - vs];
        mu = E.mu(truth(k).body);
        b = bplane_target(y, mu);
        vinf = sqrt(dot(y(4:6), y(4:6)) - 2 * mu / norm(y(1:3)));
        table_rows(k, :) = [(t - truth(k).t) / 3600, r.encounter(k).altitude - truth(k).altitude, 1e3 * (vinf - truth(k).vinf), norm(b(1:2) - truth(k).bplane(1:2))];
        fprintf('  %-10s time error %8.2f h altitude %9.1f km error %8.1f km V-infinity error %+6.1f m/s B-plane error %8.1f km\n', names{k}, table_rows(k, 1), r.encounter(k).altitude, table_rows(k, 2:4));
    end
    R = r.record(1:4:end, :);
    t = flight.epoch + R(:, 1).';
    keep = t > flight.epoch + 86400 & t < last;
    t = t(keep);
    p = R(keep, 2:4).';
    error_km = zeros(size(t));
    for i = 1:numel(t)
        error_km(i) = norm(p(:, i) - flown(t(i), '10'));
    end
    [largest, i] = max(error_km);
    fprintf('  distance from the flown trajectory: median %.3e km (%.4f AU), largest %.3e km (%.4f AU) on %s\n', median(error_km), median(error_km) / 149597870.7, largest, largest / 149597870.7, cspice_et2utc(t(i), 'C', 0));
    save(fullfile(root, 'build', ['position_error_' mode{1} '.mat']), 't', 'error_km', 'table_rows');
end
files = dir(fullfile(root, 'build', 'monte_carlo', 'flight_*.mat'));
T = nan(numel(files), 5);
A = nan(numel(files), 5);
J = nan(numel(files), 1);
for k = 1:numel(files)
    q = load(fullfile(files(k).folder, files(k).name));
    if isstruct(q.r)
        T(k, :) = ([q.r.encounter(1:5).time] - [truth.t]) / 3600;
        A(k, :) = [q.r.encounter(1:5).altitude] - [truth.altitude];
        J(k) = q.r.encounter(6).time;
    end
end
fprintf('%d random flights minus the flown trajectory\n', nnz(~isnan(J)));
for k = 1:5
    fprintf('  %-10s time median %7.2f h, 1 to 99 percent %7.2f to %7.2f h, altitude median %7.1f km, %7.1f to %7.1f km\n', names{k}, median(T(:, k), 'omitnan'), prctile(T(:, k), [1 99]), median(A(:, k), 'omitnan'), prctile(A(:, k), [1 99]));
end
save(fullfile(root, 'build', 'flight_spread.mat'), 'T', 'A', 'J');
end
