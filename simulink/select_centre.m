function centre = select_centre(position, bodies, previous)
candidates = [5 4 3 7];
enter = [6e4 9e5 6e5 4.5e7];
centre = 1;
for k = 1:4
    d = norm(position - bodies(:, candidates(k)));
    limit = enter(k);
    if previous == candidates(k)
        limit = 1.1 * limit;
    end
    if d < limit
        centre = candidates(k);
        return
    end
end
end
