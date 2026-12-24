function convergence_study()
root = setup_project();
load_kernels();
start_pool();
flight = make_flight_plan();
cases = {'ode45', '1e-8'; 'ode45', '1e-10'; 'ode45', '1e-12'; 'ode113', '1e-8'; 'ode113', '1e-10'; 'ode113', '1e-12'};
n = size(cases, 1);
worst = nan(1, n);
quiet = nan(1, n);
seconds = nan(1, n);
parfor k = 1:n
    cd(root);
    setup_project();
    load_kernels();
    folder = tempname;
    mkdir(folder);
    Simulink.fileGenControl('set', 'CacheFolder', folder, 'CodeGenFolder', folder);
    r = run_flight(default_flight_settings(), cases{k, 2}, cases{k, 1});
    d = arc_differences(r, flight);
    worst(k) = max(d);
    quiet(k) = median(d);
    seconds(k) = r.wall_time;
end
T = table(cases(:, 1), cases(:, 2), worst.', quiet.', seconds.', 'VariableNames', {'solver', 'relative_tolerance', 'largest_arc_difference_km', 'median_arc_difference_km', 'run_seconds'});
disp(T);
writetable(T, fullfile(root, 'results', 'solver_convergence.csv'));
end
