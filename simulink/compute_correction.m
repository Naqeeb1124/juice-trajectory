function [dv, miss, converged] = compute_correction(t, y, guess, body, time, bplane, planned, flight, options)
dv = guess;
miss = zeros(3, 1);
converged = false;
scale = [1; 1; 5];
previous = Inf;
for k = 1:40
    z = y;
    z(4:6) = z(4:6) + dv;
    [m, M, above_surface] = target_error(t, z, body, time, planned, flight, options);
    e = m - bplane;
    if k == 1
        miss = e;
    end
    size_e = norm(e ./ scale);
    if isnan(size_e)
        dv = zeros(3, 1);
        break
    end
    if size_e < 0.02 || (k > 4 && size_e < 1 && size_e > 0.5 * previous)
        converged = size_e < 1 && above_surface;
        break
    end
    previous = size_e;
    step = -M(:, 4:6) \ e;
    limit = 0.03;
    if norm(step) > limit
        step = step * limit / norm(step);
    end
    dv = dv + step;
end
end
