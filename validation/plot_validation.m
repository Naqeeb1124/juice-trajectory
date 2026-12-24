function plot_validation()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
blue = [37 125 224] / 255;
orange = [244 114 48] / 255;
ink = [25 25 25] / 255;
soft = [102 102 102] / 255;
origin = datetime(2000, 1, 1, 12, 0, 0);
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 13]);
a = panel(f, [0.11 0.57 0.86 0.37], soft);
names = {'fixed', blue, 'FIXED design'; 'free', orange, 'FREE design'};
for k = 1:2
    S = load(fullfile(root, 'build', ['position_error_' names{k, 1} '.mat']));
    h(k) = plot(a, origin + seconds(S.t), S.error_km / 1e6, '-', 'Color', names{k, 2}, 'LineWidth', 1.4);
end
ylabel(a, 'million km (1 AU = 149.6)');
title(a, 'Distance between design and flown trajectory', 'FontWeight', 'normal', 'Color', ink, 'FontSize', 9);
legend(a, h, names(:, 3), 'Location', 'north', 'Box', 'off', 'FontSize', 8, 'TextColor', ink);
limits = xlim(a);
b = panel(f, [0.11 0.09 0.86 0.37], soft);
flight = make_flight_plan();
N = load(fullfile(root, 'build', 'flight_nominal.mat'));
C = load(fullfile(root, 'build', 'flight_closed.mat'));
[~, i, j] = intersect(round(N.r.record(:, 1)), round(C.r.record(:, 1)));
d = vecnorm(N.r.record(i, 2:4) - C.r.record(j, 2:4), 2, 2);
keep = d > 0;
plot(b, origin + seconds(flight.epoch + N.r.record(i(keep), 1)), d(keep), '-', 'Color', blue, 'LineWidth', 1.2);
set(b, 'YScale', 'log', 'YMinorGrid', 'off', 'YMinorTick', 'off');
xlim(b, limits);
ylabel(b, 'km');
title(b, 'Distance between the Simulink flight with errors and its plan', 'FontWeight', 'normal', 'Color', ink, 'FontSize', 9);
exportgraphics(f, fullfile(root, 'results', 'figures', 'validation.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(root, 'results', 'figures', 'validation.png'), 'Resolution', 200);
close(f);
end

function a = panel(f, position, soft)
a = axes(f, 'Position', position, 'NextPlot', 'add', 'Box', 'off', 'XColor', soft, 'YColor', soft, 'FontSize', 9, 'TickDir', 'out', 'GridColor', [231 231 231] / 255, 'GridAlpha', 1);
grid(a, 'on');
end
