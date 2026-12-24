function step = bounded_step(A, b, G, shift, limit)
step = nan(3, 1);
best = Inf;
H = A.' * A;
rows = zeros(2, 3);
lower = -inf(2, 1);
upper = inf(2, 1);
for i = 1:2
    size_g = norm(G(i, :));
    if size_g > 0 && isfinite(limit(i))
        rows(i, :) = G(i, :) / size_g;
        lower(i) = (-limit(i) - shift(i)) / size_g;
        upper(i) = (limit(i) - shift(i)) / size_g;
    end
end
for first = 0:2
    for second = 0:2
        active = [first second];
        K = zeros(5);
        K(1:3, 1:3) = H;
        right = [-A.' * b; 0; 0];
        usable = true;
        for i = 1:2
            if active(i) == 0
                K(3 + i, 3 + i) = 1;
            elseif norm(rows(i, :)) == 0
                usable = false;
            else
                K(3 + i, 1:3) = rows(i, :);
                K(1:3, 3 + i) = rows(i, :).';
                right(3 + i) = lower(i) * (active(i) == 1);
                if active(i) == 2
                    right(3 + i) = upper(i);
                end
            end
        end
        if ~usable
            continue
        end
        z = K \ right;
        s = z(1:3);
        moved = rows * s;
        margin = 1e-9;
        if any(isnan(s)) || any(moved < lower - margin) || any(moved > upper + margin)
            continue
        end
        value = norm(A * s + b);
        if value < best
            best = value;
            step = s;
        end
    end
end
end
