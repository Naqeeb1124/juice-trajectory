function plot_validation()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
blue = [37 125 224] / 255;
orange = [244 114 48] / 255;
soft = [102 102 102] / 255;
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 15 7.5]);
a = axes(f, 'NextPlot', 'add', 'Box', 'off', 'XColor', soft, 'YColor', soft, 'FontSize', 9, 'TickDir', 'out', 'GridColor', [231 231 231] / 255, 'GridAlpha', 1);
grid(a, 'on');
names = {'fixed', blue, 'FIXED: ESA launch day and lunar altitude'; 'free', orange, 'FREE: physics and constraints only'};
for k = 1:2
    S = load(fullfile(root, 'build', ['position_error_' names{k, 1} '.mat']));
    h(k) = plot(a, datetime(2000, 1, 1, 12, 0, 0) + seconds(S.t), S.error_km / 1e6, '-', 'Color', names{k, 2}, 'LineWidth', 1.4);
end
ylabel(a, 'distance from the flown trajectory (million km)');
legend(a, h, names(:, 3), 'Location', 'north', 'Box', 'off', 'FontSize', 8);
exportgraphics(f, fullfile(root, 'results', 'figures', 'validation.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(root, 'results', 'figures', 'validation.png'), 'Resolution', 200);
close(f);
end
