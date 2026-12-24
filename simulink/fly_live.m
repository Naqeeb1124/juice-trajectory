function r = fly_live(seed)
if nargin < 1
    seed = 1;
end
setup_project();
load_kernels();
flight = make_flight_plan();
rng(5000 + seed);
s = default_flight_settings();
s.errors = 1;
s.seed = seed;
s.live_view = 1;
s.srp_error = flight.srp_sigma * randn;
s.injection_error = [flight.injection_sigma(1) * randn(3, 1); flight.injection_sigma(2) * randn(3, 1)];
r = run_flight(s);
print_flight('live flight', r);
end
