function build_mex(which)
root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root, 'build');
cfg = coder.config('mex');
cfg.IntegrityChecks = false;
cfg.ResponsivenessChecks = false;
cfg.ExtrinsicCalls = false;
cfg.GenerateReport = false;
s = @(varargin) coder.typeof(varargin{:});
targets = struct();
targets.ephemeris = {0, 0};
targets.lambert_solve = {zeros(3, 1), zeros(3, 1), 0, 0, 0, 0};
targets.mga_evaluate = {s(0, [1 9], [0 1]), s(0, [1 9], [0 1]), s(0, [1 8], [0 1]), s(0, [3 8], [0 1]), ...
    s(0, [3 3 8], [0 0 1]), s(0, [4 8], [0 1]), s(0, [4 8], [0 1])};
targets.match_next_leg = {0, 0, 0, zeros(3, 1), true, 0, 0, 0, 0, 0, 0};
targets.lunar_earth_assist = {zeros(3, 1), 0, 0, 0};
targets.propagate_nbody = {0, s(0, [48 1], [1 0]), 0, 0, zeros(1, 4), 0, 0, 0};
targets.nbody_acceleration = {0, zeros(3, 1), zeros(3, 1), 0, zeros(1, 4), true};
flight_file = fullfile(root, 'results', 'reference_fixed.mat');
needs_flight = nargin < 1 || any(ismember(which, {'guidance_step', 'navigation_step', 'tracking_step', 'all_bodies', 'target_error'}));
if isfile(flight_file) && needs_flight && exist('ephemeris_mex', 'file') == 3 && exist('propagate_nbody_mex', 'file') == 3
    flight = coder.Constant(make_flight_plan());
    targets.guidance_step = {0, zeros(10, 1), 0, 0, flight};
    targets.navigation_step = {0, zeros(2, 1), 0, true, zeros(3, 10), zeros(3, 10), zeros(10, 1), zeros(10), 0, 0, 0, zeros(3, 1), true, flight};
    targets.tracking_step = {0, zeros(6, 1), zeros(3, 10), zeros(3, 10), true, false, zeros(2, 1), 0, flight};
    targets.all_bodies = {0};
    targets.target_error = {0, zeros(6, 1), 0, 0, false, flight, zeros(1, 4)};
end
if nargin < 1
    which = fieldnames(targets);
end
here = pwd;
back = onCleanup(@() cd(here));
cd(out);
for k = 1:numel(which)
    n = which{k};
    codegen(n, '-config', cfg, '-args', targets.(n), '-o', [n '_mex'], '-d', fullfile(out, 'codegen', n));
end
end
