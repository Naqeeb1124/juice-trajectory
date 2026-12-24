function tests = test_flyby()
tests = functiontests(localfunctions);
end

function setupOnce(~)
setup_project();
load_kernels();
end

function test_periapsis_state_has_the_right_asymptotes(t)
mu = 398600.435507;
rng(3);
for k = 1:50
    vin = randn(3, 1);
    vin = vin / norm(vin) * (3 + 8 * rand);
    rp = 6700 + 2e4 * rand;
    vout = rotate_vinf(vin, mu, rp, 2 * pi * rand);
    y = periapsis_state(vin, vout, rp, mu);
    verifyEqual(t, norm(y(1:3)), rp, 'RelTol', 1e-12);
    verifyEqual(t, dot(y(1:3), y(4:6)), 0, 'AbsTol', 1e-7);
    verifyEqual(t, hyperbola_asymptotes(y, mu, 1), vin, 'AbsTol', 1e-9);
    verifyEqual(t, hyperbola_asymptotes(y, mu, 2), vout, 'AbsTol', 1e-9);
end
end

function test_flyby_altitude_inverts_the_turn(t)
mu = 324858.592;
vin = [5; -4; 1];
vout = rotate_vinf(vin, mu, 9000, 0.7);
g = flyby_geometry(vin, vout, mu, 6051.8);
verifyEqual(t, g.periapsis, 9000, 'RelTol', 1e-10);
verifyEqual(t, g.mismatch, 0, 'AbsTol', 1e-12);
end

function test_lunar_assist_changes_earth_energy(t)
moon = cspice_str2et('2024-08-19T21:00:00');
[re, ve] = ephemeris_mex(moon, 4);
[rm, vm] = ephemeris_mex(moon, 5);
gain = zeros(1, 72);
for k = 1:72
    direction = -(rm - re) / norm(rm - re) + 0.8 * [cosd(5 * k); sind(5 * k); 0];
    [vo, ~, ~, ok] = lunar_earth_assist_mex(3 * direction / norm(direction), moon, 2037.4, 0);
    if ok
        gain(k) = norm(vo) - 3;
    end
end
verifyGreaterThan(t, max(gain), 0.1);
verifyLessThan(t, max(abs(gain)), 1.2);
verifyGreaterThan(t, norm(vm - ve), 0.9);
end

function test_launch_state_leaves_along_the_requested_direction(t)
v = [1.2; -2.1; 0.4];
y = launch_state(v, 250);
verifyEqual(t, hyperbola_asymptotes(y, 398600.435507023, 2), v, 'AbsTol', 1e-8);
end
