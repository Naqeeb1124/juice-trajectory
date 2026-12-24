function analyse_forces()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
load_kernels();
files = dir(fullfile(here, 'kernels', 'juice_orbc_*.bsp'));
cspice_furnsh(fullfile(here, 'kernels', files(end).name));
day = 86400;
AU = 149597870.7;
o = force_model();
o(1) = 0;
step = 2 * day;
t = cspice_str2et('2023-04-20T00:00:00'):step:cspice_str2et('2031-06-01T00:00:00');
n = numel(t) - 1;
a = nan(3, n);
jump = nan(1, n);
r = nan(1, n);
flybys = cspice_str2et({'2024-08-20T00:00:00', '2025-08-31T05:28:51', '2026-09-28T11:45:12', '2029-01-17T18:33:18'});
for k = 1:n
    if min(abs(t(k) + step / 2 - flybys)) < 6 * day
        continue
    end
    y = cspice_spkezr('-28', t(k), 'ECLIPJ2000', 'NONE', '10');
    z = cspice_spkezr('-28', t(k + 1), 'ECLIPJ2000', 'NONE', '10');
    [~, q] = propagate_nbody_mex(t(k), y, t(k + 1), 1, o, 1e-13, 1e-8, 0);
    d = z - q;
    u = y(1:3) / norm(y(1:3));
    w = cross(y(1:3), y(4:6));
    w = w / norm(w);
    F = [u cross(w, u) w];
    a(:, k) = F.' * d(4:6) / step;
    jump(k) = norm(d(4:6)) * 1e6;
    r(k) = norm(y(1:3)) / AU;
end
pressure = 1361 / 299792458 * 1e-3 ./ r.^2;
area = a ./ pressure;
typical = median(abs(a(1, :)), 'omitnan');
burn = abs(area(1, :)) > 0.06 | abs(area(2, :)) > 0.03 | abs(area(3, :)) > 0.03;
fprintf('effective area to mass from the flown trajectory (m2/kg), my model uses %.5f\n', force_model_value());
edges = {'2023-04-20', '2023-11-01'; '2023-11-01', '2024-08-10'; '2024-09-01', '2025-08-20'; '2025-09-10', '2026-09-20'; '2026-10-08', '2028-12-31'; '2029-02-01', '2031-06-01'};
for k = 1:size(edges, 1)
    s = t(1:n) >= cspice_str2et([edges{k, 1} 'T00:00:00']) & t(1:n) < cspice_str2et([edges{k, 2} 'T00:00:00']) & ~burn & ~isnan(jump);
    fprintf('  %s to %s  radial %.5f  along track %.5f  normal %.5f  distance %.2f to %.2f AU  quiet arcs %d\n', edges{k, 1}, edges{k, 2}, ...
        median(area(1, s)), median(area(2, s)), median(area(3, s)), min(r(s)), max(r(s)), nnz(s));
end
found = find(burn);
total = 0;
fprintf('two-day arcs with an extra velocity change:\n');
for k = found
    fprintf('  %s  %.3f m/s\n', cspice_et2utc(t(k), 'C', 0), 1e-3 * jump(k));
    total = total + 1e-3 * jump(k);
end
fprintf('sum %.2f m/s, typical radial acceleration %.2e km/s2\n', total, typical);
save(fullfile(root, 'build', 'force_analysis.mat'), 't', 'a', 'r', 'area', 'jump');
end

function v = force_model_value()
o = force_model();
v = o(1);
end
