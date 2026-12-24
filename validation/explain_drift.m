function explain_drift()
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
root = setup_project();
load_kernels();
files = dir(fullfile(here, 'kernels', 'juice_orbc_*.bsp'));
cspice_furnsh(fullfile(here, 'kernels', files(end).name));
S = load(fullfile(root, 'build', 'force_analysis.mat'));
arcs = {'2023-07-01', '2023-11-01'; '2023-12-10', '2024-04-10'; '2024-09-10', '2024-12-20'; '2025-01-20', '2025-06-15'; '2025-10-01', '2026-01-10'; '2026-02-01', '2026-08-20'; '2026-11-01', '2027-10-25'; '2027-11-15', '2028-11-01'; '2029-03-01', '2030-06-15'; '2030-07-05', '2031-04-01'};
o = force_model();
day = 86400;
fprintf('drift from ESA states between manoeuvres\n');
for k = 1:size(arcs, 1)
    a = cspice_str2et([arcs{k, 1} 'T00:00:00']);
    b = cspice_str2et([arcs{k, 2} 'T00:00:00']);
    y0 = cspice_spkezr('-28', a, 'ECLIPJ2000', 'NONE', '10');
    y1 = cspice_spkezr('-28', b, 'ECLIPJ2000', 'NONE', '10');
    drift = zeros(1, 3);
    for m = 1:2
        q = o;
        q(1) = q(1) * (m == 2);
        [~, y] = propagate_nbody_mex(a, y0, b, 1, q, 1e-13, 1e-7, 0);
        drift(m) = norm(y(1:3) - y1(1:3));
    end
    y = y0;
    t = a;
    q = o;
    while t < b
        tn = min(t + 10 * day, b);
        s = S.t(1:end - 1) >= t - 20 * day & S.t(1:end - 1) < tn + 20 * day;
        q(1) = median(S.area(1, s), 'omitnan');
        [~, y] = propagate_nbody_mex(t, y, tn, 1, q, 1e-13, 1e-7, 0);
        t = tn;
    end
    drift(3) = norm(y(1:3) - y1(1:3));
    fprintf('  %s to %s  %4.0f days  design value %9.0f km  none %9.0f km  measured pressure %8.0f km\n', arcs{k, 1}, arcs{k, 2}, (b - a) / day, drift([2 1 3]));
end
end
