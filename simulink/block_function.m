function block_function(path, script, parameters)
add_block('simulink/User-Defined Functions/MATLAB Function', path);
chart = find(sfroot, '-isa', 'Stateflow.EMChart', 'Path', path);
chart.Script = script;
for k = 1:numel(parameters)
    d = chart.find('-isa', 'Stateflow.Data', 'Name', parameters{k});
    d.Scope = 'Parameter';
    d.Tunable = false;
end
sizes = signal_sizes();
data = chart.find('-isa', 'Stateflow.Data');
for k = 1:numel(data)
    if ~strcmp(data(k).Scope, 'Parameter')
        if isfield(sizes, data(k).Name)
            data(k).Props.Array.Size = mat2str(sizes.(data(k).Name));
        else
            data(k).Props.Array.Size = '1';
        end
    end
end
end

function s = signal_sizes()
s = struct('covariance_root', [10 10], 'last_root', [10 10], 'body_positions', [3 10], 'body_velocities', [3 10], 'sampled_positions', [3 10]);
vectors = struct('n2', {{'measurement', 'tracking_noise'}}, 'n3', {{'commanded_dv', 'true_dv', 'held_dv', 'direction', 'acceleration', ...
    'engine_acceleration', 'wheel_acceleration', 'execution_noise'}}, 'n4', {{'distance', 'approach_rate'}}, 'n6', {{'heliocentric_state', ...
    'relative_state', 'reset_state', 'state_before', 'state_rate', 'sampled_state', 'injection_error', 'burn_record', 'last_burn'}}, ...
    'n8', {{'command', 'last_command'}}, 'n10', {{'estimate', 'last_estimate'}});
groups = fieldnames(vectors);
for g = 1:numel(groups)
    list = vectors.(groups{g});
    for k = 1:numel(list)
        s.(list{k}) = [str2double(groups{g}(2:end)) 1];
    end
end
end
