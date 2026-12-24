function report = build_ephemeris(check)
if nargin < 1
    check = false;
end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if ~isfolder(fullfile(root, 'build'))
    mkdir(fullfile(root, 'build'));
end
t_start = cspice_str2et('2022-01-01T00:00:00');
t_end = cspice_str2et('2036-01-01T00:00:00');
day = 86400;
names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune'};
ids = {'10', '199', '299', '399', '301', '4', '5', '6', '7', '8'};
centers = {'0', '0', '0', '0', '399', '0', '0', '0', '0', '0'};
interval_days = [16 8 16 4 4 32 32 32 32 32];
degree = [12 14 12 13 13 12 10 8 8 8];
c = body_constants();
E = struct();
report = zeros(numel(names), 2);
for k = 1:numel(names)
    h = interval_days(k) * day;
    m = ceil((t_end - t_start) / h);
    n = degree(k) + 1;
    theta = pi * ((1:n) - 0.5) / n;
    nodes = cos(theta);
    basis = cos((0:n - 1)' * theta);
    weights = 2 / n * basis;
    weights(1, :) = weights(1, :) / 2;
    mids = t_start + h * ((1:m) - 0.5);
    t = mids + 0.5 * h * nodes.';
    s = cspice_spkgps_all(ids{k}, t(:).', centers{k});
    s = reshape(s, 3, n, m);
    coef = zeros(n, 3, m);
    for j = 1:m
        coef(:, :, j) = weights * s(:, :, j).';
    end
    E.(names{k}) = struct('t0', t_start, 'h', h, 'coef', coef);
end
E.mu = zeros(1, numel(names));
E.radius = zeros(1, numel(names));
for k = 1:numel(names)
    E.mu(k) = c.mu.(names{k});
    E.radius(k) = c.radius.(names{k});
end
E.t_start = t_start;
E.t_end = t_end;
save(fullfile(root, 'build', 'ephemeris.mat'), '-struct', 'E');
if ~check
    return
end
rng(1);
t = t_start + (t_end - t_start) * rand(1, 3000);
for k = 1:numel(names)
    exact = cspice_spkezr(ids{k}, t, 'ECLIPJ2000', 'NONE', '0');
    dr = 0;
    dv = 0;
    for j = 1:numel(t)
        [r, v] = ephemeris_mex(t(j), k);
        dr = max(dr, norm(r - exact(1:3, j)));
        dv = max(dv, norm(v - exact(4:6, j)));
    end
    report(k, :) = [dr dv];
    fprintf('%-8s position error %.3e km velocity error %.3e km/s\n', names{k}, dr, dv);
end
end

function r = cspice_spkgps_all(id, t, center)
s = cspice_spkezr(id, t, 'ECLIPJ2000', 'NONE', center);
r = s(1:3, :);
end
