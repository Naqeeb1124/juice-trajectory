function monte_carlo(runs, first_seed, name)
root = setup_project();
load_kernels();
start_pool();
flight = make_flight_plan();
parfevalOnAll(@prepare_worker, 0, root);
folder = fullfile(root, 'build', name);
if ~isfolder(folder)
    mkdir(folder);
end
tic;
parfor k = 1:runs
    rng(5000 + first_seed + k);
    s = default_flight_settings();
    s.errors = 1;
    s.seed = first_seed + k;
    s.srp_error = flight.srp_sigma * randn;
    s.injection_error = [flight.injection_sigma(1) * randn(3, 1); flight.injection_sigma(2) * randn(3, 1)];
    try
        r = run_flight(s);
        r = rmfield(r, {'flyby'});
        r.record = single(r.record(1:20:end, :));
    catch e
        r = e.message;
    end
    save_flight(fullfile(folder, sprintf('flight_%03d.mat', first_seed + k)), r);
end
fprintf('%d flights in %.0f s\n', runs, toc);
monte_carlo_summary(name);
end

function prepare_worker(root)
cd(root);
setup_project();
load_kernels();
folder = tempname;
mkdir(folder);
Simulink.fileGenControl('set', 'CacheFolder', folder, 'CodeGenFolder', folder);
end

function save_flight(file, r)
save(file, 'r');
end
