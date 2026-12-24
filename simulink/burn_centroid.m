function shift = burn_centroid(size_dv, duration, flight)
isp = flight.small_thrusters(2);
if size_dv > flight.main_engine_threshold
    isp = flight.main_engine(2);
end
L = size_dv / (isp * 9.80665e-3);
if L < 1e-4
    shift = duration * (0.5 + L / 12);
else
    shift = duration * (1 - 1 / L + 1 / (exp(L) - 1));
end
end
