function [dv, miss, converged] = compute_correction(t, y, target, options)
dv = zeros(3, 1);
miss = zeros(3, 1);
converged = false;
scale = [1; 1; 10];
for k = 1:12
    z = y;
    z(4:6) = z(4:6) + dv;
    [m, M] = target_error(t, z, target, options);
    error_now = m - target.bplane;
    if k == 1
        miss = error_now;
    end
    if norm(error_now ./ scale) < 0.01
        converged = true;
        break
    end
    step = -M(:, 4:6) \ error_now;
    limit = 0.05;
    if norm(step) > limit
        step = step * limit / norm(step);
    end
    dv = dv + step;
end
end
