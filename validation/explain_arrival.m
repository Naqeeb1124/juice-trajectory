function explain_arrival()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
load_kernels();
truth = flown_encounters();
S = load(fullfile(root, 'build', 'arrival_sweep.mat'));
rows = sortrows(S.rows, 1);
day = 86400;
best = rows(rows(:, 1) == 0, :);
flown = cspice_str2et('2031-07-21T00:00:00');
at = @(column) interp1(rows(:, end), rows(:, column), flown, 'pchip');
names = {'Moon 2024', 'Venus 2025', 'Earth 2026', 'Earth 2029'};
column = 7 + (1:4);
which = [1 3 4 5];
fprintf('arrival moved from %s to 21 July 2031\n', cspice_et2utc(best(end), 'C', 0));
fprintf('  burn %.2f to %.2f m/s, V-infinity %.4f to %.4f km/s, burn and capture %+.2f m/s\n', best(2), at(2), best(3), at(3), at(2) + at(4) - best(2) - best(4));
table_rows = zeros(4, 2);
for k = 1:4
    table_rows(k, :) = [best(column(k)) - truth(which(k)).t, at(column(k)) - truth(which(k)).t] / 3600;
    fprintf('  %-10s time error %8.2f h, with the flown arrival date %8.2f h\n', names{k}, table_rows(k, :));
end
summary = [best(2:4); at(2), at(3), at(4)];
save(fullfile(root, 'build', 'arrival_explained.mat'), 'table_rows', 'summary');
end
