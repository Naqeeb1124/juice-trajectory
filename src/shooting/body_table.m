function W = body_table(t_start, h)
[~, ~, C] = dop853_tableau();
n = numel(t_start);
W = zeros(12 * 9 * 12 + 12, n);
tau = 3600;
for k = 1:n
    for s = 1:12
        t = t_start(k) + C(s) * h(k);
        W(12 * 9 * 12 + s, k) = t;
        [rs, vs] = ephemeris_mex(t, 1);
        [~, vsp] = ephemeris_mex(t + tau, 1);
        [~, vsm] = ephemeris_mex(t - tau, 1);
        for b = 2:10
            [r, v] = ephemeris_mex(t, b);
            [~, vp] = ephemeris_mex(t + tau, b);
            [~, vm] = ephemeris_mex(t - tau, b);
            v0 = v - vs;
            a = ((vp - vsp) - (vm - vsm)) / (2 * tau);
            j = ((vp - vsp) - 2 * v0 + (vm - vsm)) / tau^2;
            W((s - 1) * 9 * 12 + (b - 2) * 12 + (1:12), k) = [r - rs; v0; a; j];
        end
    end
end
end
