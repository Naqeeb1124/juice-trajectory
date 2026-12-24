function tests = test_ephemeris()
tests = functiontests(localfunctions);
end

function test_native_ephemeris_matches_the_kernel(t)
setup_project();
load_kernels();
ids = {'10', '199', '299', '399', '301', '4', '5', '6', '7', '8'};
rng(2);
start = cspice_str2et('2022-06-01T00:00:00');
stop = cspice_str2et('2035-06-01T00:00:00');
times = start + (stop - start) * rand(1, 400);
for b = 1:10
    exact = cspice_spkezr(ids{b}, times, 'ECLIPJ2000', 'NONE', '0');
    worst = 0;
    for k = 1:numel(times)
        worst = max(worst, norm(ephemeris_mex(times(k), b) - exact(1:3, k)));
    end
    verifyLessThan(t, worst, 1e-3);
end
end
