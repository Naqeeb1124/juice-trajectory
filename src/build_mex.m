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
targets.propagate_nbody = {0, s(0, [48 1], [1 0]), 0, 0, zeros(1, 3), 0, 0, 0};
targets.nbody_acceleration = {0, zeros(3, 1), zeros(3, 1), 0, zeros(1, 3), true};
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
