function result = run_flight(settings, tolerance, solver)
if nargin < 2
    tolerance = '1e-12';
end
if nargin < 3
    solver = 'ode113';
end
load_system('juice_flight');
in = Simulink.SimulationInput('juice_flight');
in = in.setVariable('settings', settings, 'Workspace', 'juice_flight');
in = in.setModelParameter('RelTol', tolerance, 'Solver', solver);
tic;
out = sim(in);
result = summarise_flight(out, make_flight_plan());
result.wall_time = toc;
result.settings = settings;
end
