function nodes = find_perihelion_nodes(ref)
nodes = [];
limit = 0.75 * 149597870.7;
d = sqrt(sum(ref.Y(1:3, :).^2, 1));
for k = 2:numel(d) - 1
    if d(k) < limit && d(k) <= d(k - 1) && d(k) < d(k + 1)
        near = false;
        for e = 1:numel(ref.events)
            near = near || abs(ref.events(e).t - ref.t(k)) < 5 * 86400;
        end
        if ~near
            nodes(end + 1) = k;
        end
    end
end
end
