function s = default_flight_settings()
s.errors = 0;
s.closed_loop = 1;
s.seed = 1;
s.live_view = 0;
s.srp_error = 0;
s.injection_error = zeros(6, 1);
end
