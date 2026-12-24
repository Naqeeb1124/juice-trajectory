function export_numbers()
root = setup_project();
load_kernels();
f = fopen(fullfile(root, 'docs', 'numbers.tex'), 'w');
put = @(name, format, varargin) fprintf(f, ['\\newcommand{\\%s}{' format '}\n'], name, varargin{:});
flight = make_flight_plan();
files = dir(fullfile(root, 'build', 'monte_carlo', 'flight_*.mat'));
R = cell(1, numel(files));
for k = 1:numel(files)
    q = load(fullfile(files(k).folder, files(k).name));
    R{k} = q.r;
end
good = cellfun(@(r) isstruct(r) && ~isnan(r.encounter(end).time), R);
put('mcRuns', '%d', numel(R));
put('mcReached', '%d', nnz(good));
G = [R{good}];
total = 1e3 * [G.total_dv] - 1e3 * norm(flight.planned_dv);
put('mcMean', '%.1f', mean(total));
put('mcNinetyFive', '%.1f', prctile(total, 95));
put('mcNinetyNine', '%.1f', prctile(total, 99));
names = {'Moon', 'Venus', 'EarthTwo', 'EarthThree', 'Jupiter'};
index = [1 3 4 5 6];
for e = 1:5
    b = cell2mat(arrayfun(@(r) r.encounter(index(e)).bplane_error, G, 'UniformOutput', false));
    miss = vecnorm(b(1:2, :), 2, 1);
    put(['miss' names{e} 'Median'], '%.1f', median(miss));
    put(['miss' names{e} 'High'], '%.1f', prctile(miss, 99));
    if e < 5
        s = find(flight.slot_target == e + 1, 1);
        v = arrayfun(@(r) 1e3 * norm(r.burns(s, 3:5)), G);
        put(['clean' names{e} 'Mean'], '%.1f', mean(v));
        put(['clean' names{e} 'High'], '%.1f', prctile(v, 99));
    end
end
perigee = arrayfun(@(r) r.encounter(2).altitude, G);
put('perigeeMean', '%.0f', mean(perigee));
put('perigeeSpread', '%.0f', std(perigee));
put('perigeeLowest', '%.0f', min(perigee));
names = {'Moon', 'EarthOne', 'Venus', 'EarthTwo', 'EarthThree'};
A = [R{cellfun(@isstruct, R)}];
gate = delivery_gate({A.encounter}, flight);
for e = 1:5
    put(['spread' names{e}], '%.1f', gate(e).spread);
    if gate(e).passed
        put(['gate' names{e}], 'passed');
    else
        put(['gate' names{e}], 'failed');
    end
    put(['time' names{e}], '%.0f', prctile(abs(arrayfun(@(r) r.encounter(e).time_error, G)), 99) / 60);
end
S = load(fullfile(root, 'build', 'flight_nominal.mat'));
d = arc_differences(S.r, flight);
put('nominalTotal', '%.1f', 1e3 * S.r.total_dv);
put('nominalWorst', '%.3f', max(d));
put('nominalOthers', '%.3f', max(d(d < max(d))));
S = load(fullfile(root, 'build', 'flight_open.mat'));
moon = S.r.encounter(1);
if isnan(moon.time)
    put('openMoon', '%.0f', moon.distance_at_plan);
else
    put('openMoon', '%.0f', norm(moon.bplane_error(1:2)));
end
put('openJupiter', '%.0f', S.r.encounter(end).distance_at_plan / 1e6);
S = load(fullfile(root, 'build', 'flight_closed.mat'));
put('closedTotal', '%.1f', 1e3 * S.r.total_dv);
date = datetime(2000, 1, 1, 12, 0, 0) + seconds(S.r.encounter(end).time);
put('closedArrival', '%s', char(date, 'd MMMM yyyy'));
if isfile(fullfile(root, 'build', 'certified.mat'))
    C = load(fullfile(root, 'build', 'certified.mat'));
    H = C.c.history;
    base = sqrt(2 * C.p.mu(5) * (1 / C.p.jupiter_periapsis - 1 / (254 * 71492)));
    put('certUpper', '%.6f', C.c.upper);
    put('certLower', '%.6f', max(H(:, 2)));
    put('certGap', '%.2f', 1e3 * (C.c.upper - max(H(:, 2))));
    put('certCell', '%.4g', H(end, 1));
    put('certCells', '%.1f', sum(H(end, 4:7)) / 1e6);
    put('certRadius', '%.3f', C.r.radius_seconds);
    put('certTotal', '%.1f', 1e3 * (C.c.upper - base));
end
fclose(f);
export_comparison(root);
file = fullfile(root, 'results', 'solver_convergence.csv');
f = fopen(fullfile(root, 'docs', 'convergence.tex'), 'w');
if isfile(file)
    T = readtable(file);
    fprintf(f, '\\textbf{Solver choice.} The errors-off flight was repeated with two solvers and three tolerances. The table gives the difference from the MATLAB propagator between manoeuvres. From a tolerance of $10^{-10}$ both solvers reach the same 6 m, so I use \\texttt{ode113} with $10^{-12}$.\n\n');
    fprintf(f, '\\begin{center}\\begin{tabular}{lrrrr}\\toprule solver & tolerance & largest (km) & median (km) & run time (s)\\\\ \\midrule\n');
    for k = 1:height(T)
        fprintf(f, '%s & $10^{%d}$ & %.4g & %.4g & %.0f\\\\\n', T.solver{k}, round(log10(T.relative_tolerance(k))), T.largest_arc_difference_km(k), T.median_arc_difference_km(k), T.run_seconds(k));
    end
    fprintf(f, '\\bottomrule\\end{tabular}\\end{center}\n');
end
fclose(f);
end

function export_comparison(root)
f = fopen(fullfile(root, 'docs', 'comparison.tex'), 'w');
AU = 149597870.7;
names = {'Moon', 'Earth 2024', 'Venus', 'Earth 2026', 'Earth 2029'};
modes = {'fixed', 'free', 'closed'};
titles = {'Fixed', 'Free', 'Closed'};
for m = 1:3
    P.(modes{m}) = load(fullfile(root, 'build', ['position_error_' modes{m} '.mat']));
    e = P.(modes{m}).error_km;
    fprintf(f, '\\newcommand{\\au%sMedian}{%.3f}\n\\newcommand{\\au%sLargest}{%.2f}\n', titles{m}, median(e) / AU, titles{m}, max(e) / AU);
    fprintf(f, '\\newcommand{\\km%sMedian}{%.1f}\n\\newcommand{\\km%sLargest}{%.1f}\n', titles{m}, median(e) / 1e6, titles{m}, max(e) / 1e6);
end
cell_text = '& $%+.2f$ & $%+.1f$ & $%+.1f$ & %.1f ';
fprintf(f, '\\newcommand{\\designRows}{');
for k = 1:5
    fprintf(f, ['%s ' cell_text cell_text '\\\\ '], names{k}, P.fixed.table_rows(k, :), P.free.table_rows(k, :));
end
fprintf(f, '}\n');
S = load(fullfile(root, 'build', 'flight_spread.mat'));
fprintf(f, '\\newcommand{\\flightRows}{');
for k = 1:5
    fprintf(f, ['%s ' cell_text '& $%+.2f$ to $%+.2f$ & $%+.1f$ to $%+.1f$\\\\ '], names{k}, P.closed.table_rows(k, :), prctile(S.T(:, k), [1 99]), prctile(S.A(:, k), [1 99]));
end
fprintf(f, '}\n');
S = load(fullfile(root, 'build', 'other_legs.mat'));
solved = S.rows(:, 5) > 0;
gain = -min(S.rows(:, 3));
text = sprintf('Every one of the %d cases converged. ', size(S.rows, 1));
if ~all(solved)
    text = sprintf('%d of the %d cases converged. ', nnz(solved), size(S.rows, 1));
end
if gain < 0.05
    text = [text 'None lowers the cost by more than 0.05 m/s.'];
else
    text = [text sprintf('The largest saving is %.2f m/s.', gain)];
end
fprintf(f, '\\newcommand{\\otherLegsText}{%s}\n', text);
S = load(fullfile(root, 'build', 'arrival_explained.mat'));
before = S.summary(1, :);
after = S.summary(2, :);
fprintf(f, '\\newcommand{\\arrivalExtra}{%.1f}\n', after(1) + after(3) - before(1) - before(3));
fprintf(f, '\\newcommand{\\arrivalBefore}{%.0f}\n\\newcommand{\\arrivalAfter}{%.1f}\n', max(abs(S.table_rows(:, 1))), max(abs(S.table_rows(:, 2))));
fprintf(f, '\\newcommand{\\arrivalRows}{Cruise burns (m/s) & %.1f & %.1f & 208.0\\\\ Arrival V-infinity (km/s) & %.3f & %.3f & 5.749\\\\ ', before(1), after(1), before(2), after(2));
labels = {'Moon 2024', 'Venus 2025', 'Earth 2026', 'Earth 2029'};
for k = 1:4
    fprintf(f, '%s, time error (h) & $%+.1f$ & $%+.1f$ & \\\\ ', labels{k}, S.table_rows(k, :));
end
fprintf(f, '}\n');
fclose(f);
end
