function [duration, thrust, isp] = burn_duration(size_dv, mass, flight)
if size_dv > flight.main_engine_threshold
    thrust = flight.main_engine(1);
    isp = flight.main_engine(2);
else
    thrust = flight.small_thrusters(1);
    isp = flight.small_thrusters(2);
end
c = isp * 9.80665e-3;
duration = mass * (1 - exp(-size_dv / c)) * c * 1e3 / thrust;
end
