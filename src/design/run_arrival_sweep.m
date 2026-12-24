function run_arrival_sweep()
root = setup_project();
start_pool();
chains = {-4:-4:-48, 0:4:24};
for k = 1:2
    jobs(k) = parfeval(@sweep_arrival, 1, chains{k});
end
rows = sortrows(vertcat(fetchOutputs(jobs(1)), fetchOutputs(jobs(2))), 1);
rows = rows(~any(isnan(rows), 2), :);
base = rows(rows(:, 1) == 0, :);
for k = 1:size(rows, 1)
    fprintf('%s burn %.2f m/s, V-infinity %.4f km/s, burn and capture %+.2f m/s\n', cspice_et2utc(rows(k, end), 'C', 0), rows(k, 2), rows(k, 3), rows(k, 2) + rows(k, 4) - base(2) - base(4));
end
save(fullfile(root, 'build', 'arrival_sweep.mat'), 'rows');
end
