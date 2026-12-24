function make_figures()
root = setup_project();
load_kernels();
out = fullfile(root, 'results', 'figures');
if ~isfolder(out)
    mkdir(out);
end
trajectory_figure(root, out);
search_figure(root, out);
primer_figure(root, out);
correction_figure(root, out);
filter_figure(root, out);
bound_figure(root, out);
arrival_figure(root, out);
end

function c = palette()
c.blue = [37 125 224] / 255;
c.orange = [244 114 48] / 255;
c.aqua = [0 184 148] / 255;
c.ink = [25 25 25] / 255;
c.soft = [102 102 102] / 255;
c.grid = [231 231 231] / 255;
c.axis = [194 194 194] / 255;
end

function [f, a] = canvas(w, h)
c = palette();
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w h]);
a = axes(f);
dress(a, c);
end

function dress(a, c)
set(a, 'NextPlot', 'add', 'Box', 'off', 'XColor', c.soft, 'YColor', c.soft, 'FontSize', 9, 'FontName', 'Helvetica', 'TickDir', 'out', 'GridColor', c.grid, 'GridAlpha', 1, 'Layer', 'bottom', 'LineWidth', 0.6);
grid(a, 'on');
end

function finish(f, out, name)
exportgraphics(f, fullfile(out, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(f, fullfile(out, [name '.png']), 'Resolution', 200);
close(f);
end

function trajectory_figure(root, out)
c = palette();
AU = 149597870.7;
S = load(fullfile(root, 'results', 'reference_fixed.mat'));
ref = reference_from_solution(S.sol, S.options, 0.15);
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 9]);
limits = [1.75 5.7];
for k = 1:2
    a = axes(f, 'Position', [0.07 + 0.49 * (k - 1) 0.13 0.42 0.80]);
    dress(a, c);
    bodies = {3, 'Venus orbit', 225, 265; 4, 'Earth orbit', 366, 118; 7, 'Jupiter orbit', 4340, 60};
    for b = 1:3
        t = ref.t(1) + linspace(0, bodies{b, 3}, 400) * 86400;
        q = zeros(3, 400);
        for i = 1:400
            q(:, i) = ephemeris_mex(t(i), bodies{b, 1}) - ephemeris_mex(t(i), 1);
        end
        plot(a, q(1, :) / AU, q(2, :) / AU, '-', 'Color', c.axis, 'LineWidth', 0.8);
        if (k == 1 && b < 3) || (k == 2 && b == 3)
            [~, i] = max(q(1, :) * cosd(bodies{b, 4}) + q(2, :) * sind(bodies{b, 4}));
            text(a, 0.86 * q(1, i) / AU, 0.86 * q(2, i) / AU, bodies{b, 2}, 'Color', c.soft, 'FontSize', 7, 'HorizontalAlignment', 'center');
        end
    end
    plot(a, ref.Y(1, :) / AU, ref.Y(2, :) / AU, '-', 'Color', c.blue, 'LineWidth', 1.3);
    plot(a, 0, 0, 'o', 'MarkerFaceColor', [242 166 0] / 255, 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
    names = {'Launch', 'Main burn', 'Moon and Earth', 'Venus', 'Earth 2026', 'Earth 2029', 'Jupiter'};
    offset = [0.10 -0.12; 0.08 0.10; 0.08 0.16; -0.62 0.02; 0.10 -0.02; -0.80 -0.06; 0.25 0.1];
    for e = 1:numel(names)
        p = S.sol.states(1:2, e) / AU;
        plot(a, p(1), p(2), 'o', 'MarkerFaceColor', c.blue, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
        if (k == 1 && e < 7) || (k == 2 && e == 7)
            text(a, p(1) + offset(e, 1), p(2) + offset(e, 2), names{e}, 'Color', c.ink, 'FontSize', 8);
        end
    end
    axis(a, 'equal');
    xlim(a, [-1 1] * limits(k));
    ylim(a, [-1 1] * limits(k));
    xlabel(a, 'ecliptic x (AU)');
    if k == 1
        ylabel(a, 'ecliptic y (AU)');
    end
end
finish(f, out, 'trajectory');
end

function search_figure(root, out)
c = palette();
D = load(fullfile(root, 'build', 'design_joi_main.mat'));
o = D.optima;
t = cellfun(@(s) s.q.epochs(1), o);
v = cellfun(@(s) 1e3 * (s.total_dv + s.joi), o);
night = cellfun(@(s) s.p.night, o);
d = datetime(2000, 1, 1, 12, 0, 0) + seconds(t);
[f, a] = canvas(15, 8);
marks = {night, c.blue, 'night launch, 2.7 km/s limit'; ~night, c.orange, 'day launch, 2.5 km/s limit'};
for k = 1:2
    s = marks{k, 1};
    h(k) = plot(a, d(s), v(s), 'o', 'MarkerFaceColor', marks{k, 2}, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
end
ylim(a, [1600 2600]);
xlim(a, datetime(2023, [1 12], [1 31]));
esa = datetime(2023, [4 8], [5 11]);
words = {'ESA baseline, 5 Apr', 'ESA backup, 11 Aug'};
for k = 1:2
    plot(a, [esa(k) esa(k)], [1600 2600], '-', 'Color', c.soft, 'LineWidth', 0.8);
    text(a, esa(k) + days(3), 2560, words{k}, 'Color', c.soft, 'FontSize', 8);
end
xlabel(a, 'launch date of the local optimum');
ylabel(a, 'cruise plus capture burn (m/s)');
legend(a, h, marks(:, 3), 'Location', 'southeast', 'Box', 'off', 'TextColor', c.ink, 'FontSize', 8);
finish(f, out, 'search');
end

function primer_figure(root, out)
c = palette();
A = load(fullfile(root, 'build', 'nbody_night.mat'));
B = load(fullfile(root, 'build', 'nbody_free.mat'));
[f, a] = canvas(15, 7.5);
stop = cspice_str2et('2024-08-19T00:00:00');
start = B.sol.events(1).t + 3 * 86400;
sets = {A, c.orange, 'one manoeuvre'; B, c.blue, 'two manoeuvres'};
for k = 1:2
    q = sets{k, 1};
    h = primer_history(q.sol, q.q, q.info, 0.04);
    s = h.t > start & h.t < stop;
    g(k) = plot(a, datetime(2000, 1, 1, 12, 0, 0) + seconds(h.t(s)), h.magnitude(s), '-', 'Color', sets{k, 2}, 'LineWidth', 1.5);
end
x = datetime(2000, 1, 1, 12, 0, 0) + seconds([start stop]);
plot(a, x, [1 1], '-', 'Color', c.soft, 'LineWidth', 0.8);
for e = find(strcmp({B.sol.events.type}, 'dsm'))
    q = datetime(2000, 1, 1, 12, 0, 0) + seconds(B.sol.events(e).t);
    plot(a, q, 1, 'o', 'MarkerFaceColor', c.blue, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
    text(a, q, 1.05, sprintf('%.0f m/s', 1e3 * norm(B.sol.dv(:, e))), 'Color', c.ink, 'FontSize', 8, 'HorizontalAlignment', 'center');
end
xlim(a, x);
ylim(a, [0.4 1.3]);
ylabel(a, 'primer magnitude');
legend(a, g, sets(:, 3), 'Location', 'southwest', 'Box', 'off', 'TextColor', c.ink, 'FontSize', 8);
finish(f, out, 'primer');
end

function correction_figure(root, out)
c = palette();
files = dir(fullfile(root, 'build', 'monte_carlo', 'flight_*.mat'));
flight = make_flight_plan();
D = nan(numel(files), 4);
for k = 1:numel(files)
    q = load(fullfile(files(k).folder, files(k).name));
    if isstruct(q.r) && ~isnan(q.r.encounter(end).time)
        for e = 1:4
            s = find(flight.slot_target == e + 1, 1);
            D(k, e) = 1e3 * norm(q.r.burns(s, 3:5));
        end
    end
end
D = D(~any(isnan(D), 2), :);
mine = {mean(D), prctile(D, 99)};
esa = {[13.2 8.8 5.0 4.1], [32.5 25.8 14.3 9.9]};
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 7.5]);
titles = {'mean', '99th percentile'};
for k = 1:2
    a = axes(f, 'Position', [0.08 + 0.48 * (k - 1) 0.14 0.42 0.72]);
    dress(a, c);
    a.XGrid = 'off';
    b = bar(a, [mine{k}; esa{k}].', 0.78, 'EdgeColor', 'w', 'LineWidth', 1.5);
    b(1).FaceColor = c.blue;
    b(2).FaceColor = c.orange;
    for s = 1:2
        values = b(s).YData;
        text(a, b(s).XEndPoints, values, compose('%.1f', values), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 7, 'Color', c.ink);
    end
    set(a, 'XTick', 1:4, 'XTickLabel', {'Moon-Earth', 'Venus', 'Earth 26', 'Earth 29'}, 'XTickLabelRotation', 0, 'FontSize', 8);
    ylim(a, [0 40]);
    title(a, titles{k}, 'FontWeight', 'normal', 'Color', c.ink, 'FontSize', 9);
    if k == 1
        ylabel(a, 'first clean-up after the flyby (m/s)');
        legend(a, b, {sprintf('this Simulink flight, %d runs', size(D, 1)), 'ESA analysis'}, 'Location', 'northeast', 'Box', 'off', 'TextColor', c.ink, 'FontSize', 8);
    end
end
finish(f, out, 'corrections');
end

function filter_figure(root, out)
c = palette();
S = load(fullfile(root, 'build', 'flight_closed.mat'));
flight = make_flight_plan();
R = S.r.record;
fresh = abs(flight.epoch + R(:, 1) - R(:, 20)) < 1;
d = vecnorm(R(fresh, 10:12) - R(fresh, 2:4), 2, 2);
[f, a] = canvas(15, 7.5);
x = datetime(2000, 1, 1, 12, 0, 0) + seconds(flight.epoch + R(fresh, 1));
g(1) = plot(a, x, 3 * R(fresh, 22), '-', 'Color', c.orange, 'LineWidth', 1.2);
g(2) = plot(a, x, d, '-', 'Color', c.blue, 'LineWidth', 1.0);
set(a, 'YScale', 'log', 'YMinorGrid', 'off', 'YMinorTick', 'off');
ylabel(a, 'position (km)');
legend(a, g, {'three sigma of the filter', 'true error of the estimate'}, 'Location', 'southwest', 'Box', 'off', 'TextColor', c.ink, 'FontSize', 8);
finish(f, out, 'filter');
end

function bound_figure(root, out)
file = fullfile(root, 'build', 'certified.mat');
if ~isfile(file)
    return
end
c = palette();
S = load(file);
H = S.c.history;
gap = 1e3 * (S.c.upper - H(:, 2));
[f, a] = canvas(12, 7);
plot(a, H(:, 1), gap, '-o', 'Color', c.blue, 'LineWidth', 1.5, 'MarkerFaceColor', c.blue, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
set(a, 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse', 'XMinorGrid', 'off', 'YMinorGrid', 'off');
text(a, H(end, 1), gap(end), sprintf('%.2f m/s ', gap(end)), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 9, 'Color', c.ink);
xlabel(a, 'cell size (days)');
ylabel(a, 'proved gap to the best solution (m/s)');
finish(f, out, 'certified');
end

function arrival_figure(root, out)
file = fullfile(root, 'build', 'arrival_sweep.mat');
if ~isfile(file)
    return
end
c = palette();
S = load(file);
date = datetime(2000, 1, 1, 12, 0, 0) + seconds(S.rows(:, end));
cost = S.rows(:, 2) + S.rows(:, 4);
cost = cost - min(cost);
[f, a] = canvas(13, 6.5);
plot(a, date, cost, '-o', 'Color', c.blue, 'LineWidth', 1.5, 'MarkerFaceColor', c.blue, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
flyby = datetime(2031, 7, 21);
plot(a, [flyby flyby], [0 1.05 * max(cost)], '--', 'Color', c.soft, 'LineWidth', 1);
text(a, flyby + days(1), max(cost), 'first Ganymede flyby, 21 July', 'FontSize', 9, 'Color', c.ink);
[~, k] = min(cost);
text(a, date(k), 0.06 * max(cost), 'FIXED design', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9, 'Color', c.ink);
ylim(a, [0 1.1 * max(cost)]);
xlabel(a, 'arrival at Jupiter in 2031');
ylabel(a, 'extra cost (m/s)');
finish(f, out, 'arrival');
end
