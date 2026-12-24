function [truth, relative] = flown_encounters()
here = fileparts(mfilename('fullpath'));
files = dir(fullfile(here, 'kernels', 'juice_orbc_*.bsp'));
cspice_furnsh(fullfile(here, 'kernels', files(end).name));
E = load('ephemeris.mat', 'mu', 'radius');
relative = @state_from;
ids = {'301', '399', '299', '399', '399'};
guess = {'2024-08-19T21:14:55', '2024-08-20T21:56:14', '2025-08-31T05:28:51', '2026-09-28T11:45:12', '2029-01-17T18:33:18'};
body = [5 4 3 4 4];
truth = struct('body', {}, 't', {}, 'altitude', {}, 'vinf', {}, 'bplane', {});
fprintf('spacecraft ephemeris %s\n', files(end).name);
for k = 1:5
    t0 = cspice_str2et(guess{k});
    t = fminbnd(@(t) norm(state_from(t, ids{k})), t0 - 3600, t0 + 3600, optimset('TolX', 1e-3));
    [r, v] = state_from(t, ids{k});
    mu = E.mu(body(k));
    truth(k) = struct('body', body(k), 't', t, 'altitude', norm(r) - E.radius(body(k)), 'vinf', sqrt(dot(v, v) - 2 * mu / norm(r)), 'bplane', bplane_target([r; v], mu));
end
end

function [r, v] = state_from(t, center)
s = cspice_spkezr('-28', t, 'ECLIPJ2000', 'NONE', center);
r = s(1:3);
v = s(4:6);
end
