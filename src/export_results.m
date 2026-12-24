function export_results()
root = setup_project();
load_kernels();
letters = 'SHVELMJ';
files = {'design_joi_main', 'design_joi_others', 'design_cruise'};
rows = {};
for f = 1:numel(files)
    file = fullfile(root, 'build', [files{f} '.mat']);
    if ~isfile(file)
        continue
    end
    D = load(file);
    for k = 1:numel(D.optima)
        s = D.optima{k};
        dates = cellstr(cspice_et2utc(s.q.epochs, 'ISOC', 0)).';
        dates(end + 1:7) = {''};
        rows(end + 1, :) = [{files{f}, letters(s.p.sequence), s.p.night, s.p.lega, strrep(mat2str(s.p.dsm_count), ' ', '-'), 1e3 * s.total_dv, 1e3 * s.joi, ...
            norm(s.launch_vinf), norm(s.arrival_vinf), s.perihelion} dates];
    end
end
if ~isempty(rows)
    names = {'search', 'sequence', 'night_launch', 'moon_assist', 'manoeuvres_per_leg', 'cruise_dv_m_s', 'capture_dv_m_s', 'launch_vinf_km_s', 'arrival_vinf_km_s', 'perihelion_au', ...
        'launch', 'encounter_1', 'encounter_2', 'encounter_3', 'encounter_4', 'encounter_5', 'encounter_6'};
    writetable(cell2table(rows, 'VariableNames', names), fullfile(root, 'results', 'local_optima.csv'));
    fprintf('%d local optima written\n', size(rows, 1));
end
flight = make_flight_plan();
files = dir(fullfile(root, 'build', 'monte_carlo', 'flight_*.mat'));
T = zeros(numel(files), 17);
for k = 1:numel(files)
    q = load(fullfile(files(k).folder, files(k).name));
    e = q.r.encounter;
    clean = zeros(1, 4);
    for j = 1:4
        clean(j) = 1e3 * norm(q.r.burns(find(flight.slot_target == j + 1, 1), 3:5));
    end
    T(k, :) = [q.r.settings.seed, 1e3 * q.r.total_dv, clean, e(1:5).altitude, [e(1:6).time_error] / 3600];
end
names = {'seed', 'total_dv_m_s', 'clean_up_moon_earth_m_s', 'clean_up_venus_m_s', 'clean_up_earth_2026_m_s', 'clean_up_earth_2029_m_s', ...
    'moon_altitude_km', 'earth_2024_altitude_km', 'venus_altitude_km', 'earth_2026_altitude_km', 'earth_2029_altitude_km', ...
    'moon_time_error_h', 'earth_2024_time_error_h', 'venus_time_error_h', 'earth_2026_time_error_h', 'earth_2029_time_error_h', 'jupiter_time_error_h'};
writetable(array2table(T, 'VariableNames', names), fullfile(root, 'results', 'monte_carlo_flights.csv'));
fprintf('%d flights written\n', size(T, 1));
end
