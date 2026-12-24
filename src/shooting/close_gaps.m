function [x, info] = close_gaps(q, verbose)
x = q.x0;
nl = numel(q.legs);
w = repmat([1e-5; 1e-5; 1e-5; 50; 50; 50], nl, 1);
[res, J] = match_residuals(x, q);
f = norm(w .* res);
info.history = f;
for it = 1:60
    A = (w .* J) .* q.scale.';
    if isfield(q.settings, 'freeze')
        A(:, q.settings.freeze) = 0;
    end
    step = -pinv(A, 1e-10 * norm(A)) * (w .* res);
    limit = max(abs(step)) / 3;
    if limit > 1
        step = step / limit;
    end
    a = 1;
    accepted = false;
    for ls = 1:14
        xn = x + a * step .* q.scale;
        try
            [rn, Jn] = match_residuals(xn, q);
            fn = norm(w .* rn);
        catch
            fn = Inf;
        end
        if isfinite(fn) && fn < f * (1 - 1e-4 * a)
            accepted = true;
            break
        end
        a = a / 2;
    end
    if ~accepted
        break
    end
    x = xn;
    res = rn;
    J = Jn;
    f = fn;
    info.history(end + 1) = f;
    if verbose
        fprintf('gap iteration %2d  weighted residual %.3e  step %.3f  largest position gap %.3e km\n', it, f, a, max(abs(res(mod((0:numel(res) - 1), 6) < 3))));
    end
    if f < 1e-9
        break
    end
end
R = reshape(res, 6, []);
info.position_gap = max(sqrt(sum(R(1:3, :).^2, 1)));
info.velocity_gap = max(sqrt(sum(R(4:6, :).^2, 1)));
info.converged = info.position_gap < 1;
end
