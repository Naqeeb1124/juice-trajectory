function build_displays(p)
names = {'elapsed_time', 'heliocentric_state', 'distance', 'closest_approach', 'total_dv', 'mass', 'estimate', 'covariance_root', 'estimate_time', ...
    'phase', 'command', 'execute', 'slot', 'body_positions', 'relative_state', 'centre'};
block_inputs(p, names);
block_function([p '/Filter Uncertainty'], sprintf(['function [position_sigma, velocity_sigma, pressure_sigma] = uncertainty(covariance_root)\n' ...
    'position_sigma = norm(covariance_root(1:3, :), ''fro'');\nvelocity_sigma = norm(covariance_root(4:6, :), ''fro'');\npressure_sigma = norm(covariance_root(7, :));\nend']), {});
scopes = {'Velocity Change Used', 'total_dv/1'; 'Mission Phase', 'phase/1'; 'Distance To Venus Earth Moon Jupiter', 'distance/1'; 'Position Uncertainty', 'Filter Uncertainty/1'; 'Velocity Uncertainty', 'Filter Uncertainty/2'};
add_line(p, 'covariance_root/1', 'Filter Uncertainty/1');
for k = 1:size(scopes, 1)
    add_block('simulink/Sinks/Scope', [p '/' scopes{k, 1}]);
    set_param([p '/' scopes{k, 1}], 'OpenAtSimulationStart', 'off');
    add_line(p, scopes{k, 2}, [scopes{k, 1} '/1'], 'autorouting', 'on');
end
add_block('simulink/Sinks/Terminator', [p '/Crossing Detected']);
add_line(p, 'closest_approach/1', 'Crossing Detected/1');
record = {'elapsed_time', 'heliocentric_state', 'total_dv', 'mass', 'estimate', 'estimate_time', 'phase', 'Filter Uncertainty/1', 'Filter Uncertainty/2', 'Filter Uncertainty/3'};
logger(p, 'Six Hour Record', record, 'six_hour_record', '21600');
q = [p '/Flyby Recorder'];
add_block('built-in/Subsystem', q);
add_block('simulink/Ports & Subsystems/Enable', [q '/Enable']);
block_inputs(q, {'elapsed_time', 'heliocentric_state', 'distance'});
logger(q, 'Close Range Record', {'elapsed_time', 'heliocentric_state', 'distance'}, 'flyby_record', '-1');
block_function([p '/Close To A Body'], sprintf('function near = test(distance)\nlimit = [1e6; 1e6; 1e6; 2e7];\nnear = double(any(distance < limit));\nend'), {});
block_wire(p, {'distance/1', 'Close To A Body/1'; 'Close To A Body/1', 'Flyby Recorder/Enable'; 'elapsed_time/1', 'Flyby Recorder/1'; 'heliocentric_state/1', 'Flyby Recorder/2'; 'distance/1', 'Flyby Recorder/3'});
q = [p '/Manoeuvre Recorder'];
add_block('built-in/Subsystem', q);
add_block('simulink/Ports & Subsystems/Enable', [q '/Enable']);
block_inputs(q, {'elapsed_time', 'slot', 'command', 'mass', 'total_dv'});
logger(q, 'Burn Record', {'elapsed_time', 'slot', 'command', 'mass', 'total_dv'}, 'manoeuvre_record', '1200');
block_wire(p, {'execute/1', 'Manoeuvre Recorder/Enable'; 'elapsed_time/1', 'Manoeuvre Recorder/1'; 'slot/1', 'Manoeuvre Recorder/2'; 'command/1', 'Manoeuvre Recorder/3'; 'mass/1', 'Manoeuvre Recorder/4'; 'total_dv/1', 'Manoeuvre Recorder/5'});
held = {'elapsed_time', 'heliocentric_state', 'body_positions', 'distance', 'total_dv'};
for k = 1:numel(held)
    add_block('built-in/ZeroOrderHold', [p '/Sample ' strrep(held{k}, '_', ' ')], 'SampleTime', 'flight.step');
    add_line(p, [held{k} '/1'], ['Sample ' strrep(held{k}, '_', ' ') '/1'], 'autorouting', 'on');
end
block_function([p '/Live Three Dimensional View'], sprintf(['function show(elapsed_time, heliocentric_state, estimate, body_positions, distance, phase, total_dv, position_sigma, flight, settings)\n' ...
    'coder.extrinsic(''live_view'');\npersistent last\nif isempty(last)\n    last = -1e9;\nend\nif settings.live_view > 0\n    pause_length = 4 * 86400;\n' ...
    '    if any(distance < [5e5; 5e5; 1e5; 5e6])\n        pause_length = flight.step;\n    end\n    if elapsed_time - last >= pause_length\n        last = elapsed_time;\n' ...
    '        live_view(elapsed_time, heliocentric_state, estimate, body_positions, distance, phase, total_dv, position_sigma, flight);\n    end\nend\nend']), {'flight', 'settings'});
view_name = 'Live Three Dimensional View';
block_wire(p, {'Sample elapsed time/1', [view_name '/1']; 'Sample heliocentric state/1', [view_name '/2']; 'estimate/1', [view_name '/3']; 'Sample body positions/1', [view_name '/4']; ...
    'Sample distance/1', [view_name '/5']; 'phase/1', [view_name '/6']; 'Sample total dv/1', [view_name '/7']; 'Filter Uncertainty/1', [view_name '/8']});
for n = {'relative_state', 'centre'}
    add_block('simulink/Sinks/Terminator', [p '/End ' strrep(n{1}, '_', ' ')]);
    add_line(p, [n{1} '/1'], ['End ' strrep(n{1}, '_', ' ') '/1']);
end
end

function logger(p, name, signals, variable, sample)
add_block('simulink/Signal Routing/Mux', [p '/' name ' Mux'], 'Inputs', num2str(numel(signals)));
for k = 1:numel(signals)
    source = signals{k};
    if ~contains(source, '/')
        source = [source '/1'];
    end
    add_line(p, source, sprintf('%s Mux/%d', name, k), 'autorouting', 'on');
end
if ~strcmp(sample, '-1')
    add_block('built-in/ZeroOrderHold', [p '/' name ' Sampling'], 'SampleTime', sample);
    add_line(p, [name ' Mux/1'], [name ' Sampling/1']);
    last = [name ' Sampling/1'];
else
    last = [name ' Mux/1'];
end
add_block('simulink/Sinks/To Workspace', [p '/' name], 'VariableName', variable, 'SaveFormat', 'Array', 'MaxDataPoints', 'inf');
add_line(p, last, [name '/1']);
end
