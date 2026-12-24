function tests = test_propagator()
tests = functiontests(localfunctions);
end

function setupOnce(t)
setup_project();
load_kernels();
t.TestData.t0 = cspice_str2et('2024-03-01T00:00:00');
[rs, vs] = ephemeris_mex(t.TestData.t0, 1);
[re, ve] = ephemeris_mex(t.TestData.t0, 4);
t.TestData.y0 = [re - rs + [3e6; -2e6; 1e5]; ve - vs + [1; -2.5; 0.3]];
t.TestData.options = [1.3 * 85 / 5900 1 1 1];
end

function test_partials_of_acceleration(t)
r = t.TestData.y0(1:3);
v = t.TestData.y0(4:6);
o = t.TestData.options;
for center = [1 4]
    [rc, vc] = ephemeris_mex(t.TestData.t0, center);
    [rs, vs] = ephemeris_mex(t.TestData.t0, 1);
    q = r + rs - rc;
    w = v + vs - vc;
    [~, G, H, b] = nbody_acceleration_mex(t.TestData.t0, q, w, center, o, true);
    Gn = zeros(3);
    Hn = zeros(3);
    for k = 1:3
        d = zeros(3, 1);
        d(k) = 100;
        ap = nbody_acceleration_mex(t.TestData.t0, q + d, w, center, o, true);
        am = nbody_acceleration_mex(t.TestData.t0, q - d, w, center, o, true);
        Gn(:, k) = (ap - am) / 200;
        d(k) = 1;
        ap = nbody_acceleration_mex(t.TestData.t0, q, w + d, center, o, true);
        am = nbody_acceleration_mex(t.TestData.t0, q, w - d, center, o, true);
        Hn(:, k) = (ap - am) / 2;
    end
    verifyEqual(t, G, Gn, 'AbsTol', 1e-5 * norm(G));
    verifyEqual(t, H, Hn, 'AbsTol', 1e-3 * norm(H) + 1e-18);
    ob = o;
    ob(1) = o(1) + 0.01;
    ap = nbody_acceleration_mex(t.TestData.t0, q, w, center, ob, true);
    a0 = nbody_acceleration_mex(t.TestData.t0, q, w, center, o, true);
    verifyEqual(t, b, (ap - a0) / 0.01, 'AbsTol', 1e-5 * norm(b));
end
end

function test_centre_switch_consistency(t)
t0 = t.TestData.t0;
t1 = t0 + 20 * 86400;
o = t.TestData.options;
[~, ys] = propagate_nbody_mex(t0, t.TestData.y0, t1, 1, o, 1e-13, 1e-6, 0);
y = to_center(t.TestData.y0, t0, 1, 4);
[~, ye] = propagate_nbody_mex(t0, y, t1, 4, o, 1e-13, 1e-6, 0);
back = to_center(ye, t1, 4, 1);
fprintf('centre switch difference %.3e km\n', norm(back(1:3) - ys(1:3)));
verifyLessThan(t, norm(back(1:3) - ys(1:3)), 0.05);
end

function test_reversibility(t)
t0 = t.TestData.t0;
t1 = t0 + 300 * 86400;
o = t.TestData.options;
[~, y1] = propagate_nbody_mex(t0, t.TestData.y0, t1, 1, o, 1e-13, 1e-6, 0);
[~, y0] = propagate_nbody_mex(t1, y1, t0, 1, o, 1e-13, 1e-6, 0);
fprintf('reversal error %.3e km over 300 days\n', norm(y0(1:3) - t.TestData.y0(1:3)));
verifyLessThan(t, norm(y0(1:3) - t.TestData.y0(1:3)), 0.05);
end

function test_state_transition_matrix(t)
t0 = t.TestData.t0;
t1 = t0 + 60 * 86400;
o = t.TestData.options;
Y0 = [t.TestData.y0; reshape([eye(6) zeros(6, 1)], 42, 1)];
[~, Y] = propagate_nbody_mex(t0, Y0, t1, 1, o, 1e-13, 1e-6, 0);
Phi = reshape(Y(7:48), 6, 7);
worst = 0;
for k = 1:6
    h = 10;
    if k > 3
        h = 1e-5;
    end
    d = zeros(6, 1);
    d(k) = h;
    [~, a] = propagate_nbody_mex(t0, t.TestData.y0 + d, t1, 1, o, 1e-13, 1e-6, 0);
    [~, b] = propagate_nbody_mex(t0, t.TestData.y0 - d, t1, 1, o, 1e-13, 1e-6, 0);
    worst = max(worst, norm((a - b) / (2 * h) - Phi(:, k)) / norm(Phi(:, k)));
end
fprintf('worst STM column error %.3e\n', worst);
verifyLessThan(t, worst, 1e-4);
end

function test_flyby_event(t)
t0 = cspice_str2et('2024-06-01T00:00:00');
y0 = [-9e5; 2e5; 1e4; 3; -0.55; 0];
[~, ~, ~, te, ye] = propagate_nbody_mex(t0, y0, t0 + 8 * 86400, 4, t.TestData.options, 1e-13, 1e-6, 4);
verifyFalse(t, isnan(te));
verifyLessThan(t, abs(dot(ye(1:3), ye(4:6))) / (norm(ye(1:3)) * norm(ye(4:6))), 1e-9);
end
