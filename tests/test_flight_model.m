function tests = test_flight_model()
tests = functiontests(localfunctions);
end

function setupOnce(t)
setup_project();
load_kernels();
folder = tempname;
mkdir(folder);
t.TestData.folder = Simulink.fileGenControl('getConfig');
Simulink.fileGenControl('set', 'CacheFolder', folder, 'CodeGenFolder', folder);
load_system('juice_flight');
t.TestData.flight = make_flight_plan();
end

function teardownOnce(t)
close_system('juice_flight', 0);
Simulink.fileGenControl('setConfig', 'config', t.TestData.folder);
end

function test_model_plan_is_the_current_plan(t)
workspace = get_param('juice_flight', 'ModelWorkspace');
stored = getVariable(workspace, 'flight');
verifyEqual(t, stored, t.TestData.flight, 'RelTol', 1e-9);
end

function test_model_holds_no_optimiser_and_no_kernel_reader(t)
charts = find(sfroot, '-isa', 'Stateflow.EMChart');
charts = charts(startsWith({charts.Path}, 'juice_flight'));
verifyGreaterThan(t, numel(charts), 5);
used = {'guidance_step', 'lookahead_correction', 'compute_correction', 'target_error', 'bounded_step', 'navigation_step', 'filter_propagate', 'filter_update', ...
    'filter_manoeuvre', 'tracking_step', 'tracking_geometry', 'station_state', 'all_bodies', 'ephemeris', 'propagate_nbody', 'nbody_acceleration'};
text = [{charts.Script}, cellfun(@(n) fileread(which(n)), used, 'UniformOutput', false)];
for word = {'fmincon', 'casadi', 'MultiStart', 'cspice', 'optimize_match', 'multistart_design'}
    verifyFalse(t, any(contains(text, word{1}, 'IgnoreCase', true)), word{1});
end
end

function test_live_view_is_off_by_default(t)
verifyEqual(t, default_flight_settings().live_view, 0);
verifyEqual(t, getSimulinkBlockHandle('juice_flight/Displays/Live Three Dimensional View') > 0, true);
end

function test_flight_without_errors_follows_the_propagator(t)
r = short_flight(default_flight_settings(), 300);
d = arc_differences(r, t.TestData.flight);
verifyGreaterThan(t, numel(d), 3);
verifyLessThan(t, max(d), 1);
verifyEqual(t, 1e3 * r.total_dv, 1e3 * norm(t.TestData.flight.planned_dv), 'AbsTol', 0.5);
end

function test_open_loop_misses_the_moon(t)
flight = t.TestData.flight;
s = default_flight_settings();
s.closed_loop = 0;
s.injection_error = [0; 0; 0; 1; -1; 1] * 1e-3;
r = short_flight(s, (flight.target_time(1) - flight.epoch) / 86400);
moon = ephemeris_mex(flight.target_time(1), 5) - ephemeris_mex(flight.target_time(1), 1);
verifyGreaterThan(t, norm(r.record(end, 2:4).' - moon), 1e4);
end

function r = short_flight(settings, days)
in = Simulink.SimulationInput('juice_flight');
in = in.setVariable('settings', settings, 'Workspace', 'juice_flight');
in = in.setModelParameter('StopTime', num2str(round(days) * 86400));
r = summarise_flight(sim(in), make_flight_plan());
end
