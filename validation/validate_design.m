function validate_design()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
load_kernels();
files = dir(fullfile(here, 'kernels', 'juice_orbc_*.bsp'));
cspice_furnsh(fullfile(here, 'kernels', files(end).name));
E = load('ephemeris.mat', 'mu', 'radius');
names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter'};
ids = {'10', '199', '299', '399', '301', '4', '5'};
guess = {'2024-08-19T21:14:55', '2024-08-20T21:56:14', '2025-08-31T05:28:51', '2026-09-28T11:45:12', '2029-01-17T18:33:18'};
body = [5 4 3 4 4];
truth = struct('t', {}, 'altitude', {}, 'vinf', {}, 'bplane', {});
fprintf('spacecraft ephemeris %s\n', files(end).name);
for k = 1:5
    t0 = cspice_str2et(guess{k});
    f = @(t) norm(relative(t, ids{body(k)}));
    t = fminbnd(f, t0 - 3600, t0 + 3600, optimset('TolX', 1e-3));
    [r, v] = relative(t, ids{body(k)});
    y = [r; v];
    b = bplane_target(y, E.mu(body(k)));
    truth(k) = struct('t', t, 'altitude', norm(r) - E.radius(body(k)), 'vinf', sqrt(dot(v, v) - 2 * E.mu(body(k)) / norm(r)), 'bplane', b(1:2));
    fprintf('  ESA %-6s %s altitude %9.1f km V-infinity %.4f km/s\n', names{body(k)}, cspice_et2utc(t, 'C', 0), truth(k).altitude, truth(k).vinf);
end
for name = {'fixed', 'free'}
    S = load(fullfile(root, 'results', ['reference_' name{1} '.mat']));
    sol = S.sol;
    fprintf('%s delta-v %.2f m/s arrival %s V-infinity %.4f km/s\n', upper(name{1}), 1e3 * sol.total_dv, cspice_et2utc(sol.events(end).t, 'C', 0), S.information.arrival_vinf);
    f = find(strcmp({sol.events.type}, 'flyby'));
    moon = f(1);
    ym = to_center(sol.states(:, moon), sol.events(moon).t, 1, 4);
    [~, ~, ~, te, ye] = propagate_nbody_mex(sol.events(moon).t, ym, sol.events(moon).t + 2 * 86400, 4, S.options, 1e-13, 1e-7, 4);
    states = {to_center(sol.states(:, moon), sol.events(moon).t, 1, 5), ye};
    times = [sol.events(moon).t te];
    for j = f(2:end)
        states{end + 1} = to_center(sol.states(:, j), sol.events(j).t, 1, sol.events(j).body);
        times(end + 1) = sol.events(j).t;
    end
    for k = 1:5
        y = states{k};
        b = bplane_target(y, E.mu(body(k)));
        vinf = sqrt(dot(y(4:6), y(4:6)) - 2 * E.mu(body(k)) / norm(y(1:3)));
        fprintf('  %-6s time error %8.2f h altitude %9.1f km error %8.1f km V-infinity error %+.4f km/s B-plane error %8.1f km\n', names{body(k)}, ...
            (times(k) - truth(k).t) / 3600, norm(y(1:3)) - E.radius(body(k)), norm(y(1:3)) - E.radius(body(k)) - truth(k).altitude, vinf - truth(k).vinf, norm(b(1:2) - truth(k).bplane));
    end
    ref = reference_from_solution(sol, S.options, 0.2);
    t = max(ref.t(1), cspice_str2et('2023-04-15T00:00:00')):86400:min(ref.t(end), cspice_str2et('2031-07-18T00:00:00'));
    error_km = zeros(size(t));
    for i = 1:numel(t)
        j = find(ref.t <= t(i), 1, 'last');
        y = ref.Y(:, j);
        e = find(ref.event_node == j, 1);
        if ~isempty(e)
            y(4:6) = y(4:6) + sol.dv(:, e);
        end
        [~, y] = propagate_nbody_mex(ref.t(j), y, t(i), 1, S.options, 1e-12, 1e-6, 0);
        error_km(i) = norm(y(1:3) - relative(t(i), '10'));
    end
    fprintf('  position error over cruise: median %.3e km (%.4f AU), largest %.3e km (%.4f AU) on %s\n', median(error_km), median(error_km) / 149597870.7, ...
        max(error_km), max(error_km) / 149597870.7, cspice_et2utc(t(find(error_km == max(error_km), 1)), 'C', 0));
    save(fullfile(root, 'build', ['position_error_' name{1} '.mat']), 't', 'error_km');
end
fprintf('Jupiter arrival from hyperbolic energy\n');
arrival = cspice_str2et('2031-07-21T06:30:37');
for d = [100 60 30 10 5 2 1]
    [r, v] = relative(arrival - d * 86400, '5');
    fprintf('  %4.0f days before: distance %.3e km speed %.4f km/s V-infinity %.4f km/s\n', d, norm(r), norm(v), sqrt(dot(v, v) - 2 * E.mu(7) / norm(r)));
end
fprintf('force model drift from ESA states\n');
arcs = {'2023-07-01', '2023-09-01'; '2024-09-10', '2024-12-20'; '2025-01-20', '2025-07-20'; '2025-10-01', '2026-08-01'; '2026-11-01', '2028-11-01'; '2029-03-01', '2031-04-01'};
o = force_model();
for k = 1:size(arcs, 1)
    a = cspice_str2et([arcs{k, 1} 'T00:00:00']);
    b = cspice_str2et([arcs{k, 2} 'T00:00:00']);
    [r, v] = relative(a, '10');
    drift = zeros(1, 2);
    for m = 1:2
        q = o;
        q(1) = q(1) * (m == 1);
        [~, y] = propagate_nbody_mex(a, [r; v], b, 1, q, 1e-13, 1e-7, 0);
        drift(m) = norm(y(1:3) - relative(b, '10'));
    end
    fprintf('  %s to %s drift %.1f km (without solar pressure %.1f km)\n', arcs{k, 1}, arcs{k, 2}, drift);
end
end

function [r, v] = relative(t, center)
s = cspice_spkezr('-28', t, 'ECLIPJ2000', 'NONE', center);
r = s(1:3);
v = s(4:6);
end
