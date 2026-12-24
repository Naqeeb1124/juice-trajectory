function monte_carlo_summary(name)
root = fileparts(fileparts(mfilename('fullpath')));
files = dir(fullfile(root, 'build', name, 'flight_*.mat'));
S.results = cell(1, numel(files));
for k = 1:numel(files)
    q = load(fullfile(files(k).folder, files(k).name));
    S.results{k} = q.r;
end
flight = make_flight_plan();
good = cellfun(@isstruct, S.results);
R = [S.results{good}];
reached = arrayfun(@(r) ~isnan(r.encounter(end).time), R);
fprintf('completed %d of %d, reached Jupiter %d\n', nnz(good), numel(good), nnz(reached));
R = R(reached);
names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter'};
for e = [1 3:numel(R(1).encounter)]
    b = cell2mat(arrayfun(@(r) r.encounter(e).bplane_error, R, 'UniformOutput', false));
    miss = vecnorm(b(1:2, :), 2, 1);
    fprintf('  %-8s delivery error median %.2f km, 95 percent %.2f km, 99 percent %.2f km, time 95 percent %.2f s\n', names{R(1).encounter(e).body}, ...
        median(miss), prctile(miss, 95), prctile(miss, 99), prctile(abs(b(3, :)), 95));
end
g = delivery_gate({R.encounter}, flight);
for k = 1:numel(g)
    verdict = 'FAILED';
    if g(k).passed
        verdict = 'passed';
    end
    fprintf('  %-10s radial spread at 99 percent %7.1f km, published limit %6.1f km, lowest altitude %7.1f km, %s\n', g(k).name, g(k).spread, g(k).limit, g(k).lowest, verdict);
end
size_of = @(r) accumarray(r.burns(:, 2), 1e3 * vecnorm(r.burns(:, 3:5), 2, 2), [numel(flight.slot_time) 1]);
D = cell2mat(arrayfun(size_of, R, 'UniformOutput', false));
labels = {'launch correction', 'main burn', 'main burn clean-up', 'targeting', 'flyby clean-up', 'flyby trim'};
for k = 1:numel(flight.slot_time)
    fprintf('  slot %2d %s %-20s mean %8.3f std %7.3f 99 percent %8.3f m/s\n', k, cspice_et2utc(flight.slot_time(k), 'C', 0), labels{flight.slot_kind(k)}, mean(D(k, :)), std(D(k, :)), prctile(D(k, :), 99));
end
planned = 1e3 * norm(flight.planned_dv);
total = arrayfun(@(r) 1e3 * r.total_dv, R);
fprintf('  planned %.2f m/s, correction mean %.2f, 95 percent %.2f, 99 percent %.2f m/s\n', planned, mean(total) - planned, prctile(total, 95) - planned, prctile(total, 99) - planned);
end
