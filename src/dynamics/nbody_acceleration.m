function [acc, dadr, dadv, dadb] = nbody_acceleration(t, r, v, center, options, partials)
E = coder.load('ephemeris.mat', 'mu');
[bodies, rates] = all_bodies(t);
[acc, dadr, dadv, dadb] = nbody_core(r, v, center, bodies, rates, E.mu, options, partials);
end
