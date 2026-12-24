function [dv, miss, converged] = compute_correction(t, y, guess, body, time, bplane, planned, time_after_next, flight, options)
dv = guess;
miss = zeros(3, 1);
converged = false;
speed = 5;
W = diag([1; 1; speed]) / time_after_next;
for k = 1:20
    z = y;
    z(4:6) = z(4:6) + dv;
    [m, M] = target_error(t, z, body, time, planned, flight, options);
    e = m - bplane;
    if k == 1
        miss = e;
    end
    A = [eye(3); W * M(:, 4:6)];
    r = [dv - guess; W * e];
    step = -(A \ r);
    limit = 0.03;
    if norm(step) > limit
        step = step * limit / norm(step);
    end
    dv = dv + step;
    if norm(step) < 1e-9 || (k > 6 && norm(step) < 1e-7)
        converged = true;
        break
    end
end
end
