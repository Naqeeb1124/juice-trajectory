function p = design_constraints()
p.launch_window = cspice_str2et({'2023-01-01T00:00:00', '2023-12-31T00:00:00'});
p.launch_vinf_day = 2.5;
p.launch_vinf_night = 2.7;
p.declination = [-8 2];
p.perihelion_min = 0.64;
p.arrival_vinf_max = 7.0;
p.latest_arrival = cspice_str2et('2033-12-31T00:00:00');
p.flyby_altitude_min = 300;
p.moon_altitude_min = 300;
p.jupiter_orbit = [14 240];
p.joi_weight = 1;
end
