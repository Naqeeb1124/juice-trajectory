function build_mission_manager(model, position)
path = [model '/Mission Manager'];
add_block('sflib/Chart', path, 'Position', position);
chart = find(sfroot, '-isa', 'Stateflow.Chart', 'Path', path);
chart.ActionLanguage = 'MATLAB';
chart.ChartUpdate = 'DISCRETE';
chart.SampleTime = '1200';
chart.Decomposition = 'PARALLEL_AND';
names = {'ephemeris_time', 'distance'};
for k = 1:2
    d = Stateflow.Data(chart);
    d.Name = names{k};
    d.Scope = 'Input';
end
names = {'phase', 'target', 'compute', 'execute', 'slot', 'campaign'};
for k = 1:6
    d = Stateflow.Data(chart);
    d.Name = names{k};
    d.Scope = 'Output';
    d.Props.InitialValue = '0';
    d.DataType = 'double';
end
d = Stateflow.Data(chart);
d.Name = 'flight';
d.Scope = 'Parameter';
d.Tunable = false;

phase = region(chart, 'Flight_Phase', [20 20 760 330]);
launch = state(phase, sprintf('Launch\nentry: phase = 0; target = 1; campaign = 1;'), [40 70 210 70]);
cruise = state(phase, sprintf('Cruise\nentry: phase = 1; campaign = 0;'), [290 70 210 70]);
approach = state(phase, sprintf('Approach\nentry: phase = 2; campaign = 1;'), [540 70 210 70]);
flyby = state(phase, sprintf('Flyby\nentry: phase = 3;'), [540 240 210 70]);
clean = state(phase, sprintf('Clean_Up\nentry: phase = 4; target = target + 1;'), [290 240 210 70]);
arrival = state(phase, sprintf('Arrival\nentry: phase = 5;'), [40 240 210 70]);
start(phase, launch);
join(phase, launch, cruise, '[ephemeris_time > flight.epoch + 40 * 86400]');
join(phase, cruise, approach, '[ephemeris_time > flight.target_time(target) - flight.campaign_before]');
join(phase, approach, arrival, '[target == numel(flight.target_time) && ephemeris_time > flight.target_time(target)]');
join(phase, approach, flyby, '[target < numel(flight.target_time) && ephemeris_time > flight.target_time(target) - 86400]');
join(phase, flyby, clean, '[ephemeris_time > flight.target_time(target) + flight.exclusion_after_target]');
join(phase, clean, cruise, '[ephemeris_time > flight.target_time(target - 1) + flight.campaign_after]');

timing = region(chart, 'Manoeuvre_Timing', [20 380 760 330]);
waiting = state(timing, sprintf('Waiting\nentry: slot = slot + 1; compute = 0; execute = 0;'), [40 440 260 80]);
decide = state(timing, sprintf('Decide\nentry: compute = 1;'), [440 440 260 80]);
hold = state(timing, sprintf('Hold_Command\nentry: compute = 0;'), [440 600 260 80]);
burn = state(timing, sprintf('Start_Burn\nentry: execute = 1;'), [40 600 260 80]);
start(timing, waiting);
join(timing, waiting, decide, '[slot <= numel(flight.slot_time) && ephemeris_time >= flight.slot_time(min(slot, numel(flight.slot_time))) - flight.decision_lead - 1]');
join(timing, decide, hold, '[true]');
join(timing, hold, burn, '[ephemeris_time >= flight.slot_time(slot) - 1]');
join(timing, burn, waiting, '[true]');
end

function s = region(chart, name, position)
s = Stateflow.State(chart);
s.LabelString = name;
s.Position = position;
end

function s = state(parent, label, position)
s = Stateflow.State(parent);
s.LabelString = label;
s.Position = position;
end

function start(parent, target)
t = Stateflow.Transition(parent);
t.Destination = target;
t.DestinationOClock = 0;
x = target.Position(1) + target.Position(3) / 2;
t.SourceEndpoint = [x target.Position(2) - 25];
t.MidPoint = [x target.Position(2) - 12];
end

function join(parent, a, b, label)
t = Stateflow.Transition(parent);
t.Source = a;
t.Destination = b;
t.LabelString = label;
end
