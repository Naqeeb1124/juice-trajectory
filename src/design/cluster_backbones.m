function out = cluster_backbones(S, earliest, span_days, limit)
n = numel(S.sequence);
L = S.list;
out = zeros(0, size(L, 2));
if isempty(L)
    return
end
L = L(L(:, 1) >= earliest, :);
L = sortrows(L, 3 * n - 1);
for k = 1:size(L, 1)
    same = false;
    for j = 1:size(out, 1)
        if isequal(L(k, n + 1:3 * n - 2), out(j, n + 1:3 * n - 2)) && max(abs(L(k, 1:n - 1) - out(j, 1:n - 1))) < span_days * 86400
            same = true;
        end
    end
    if ~same && size(out, 1) < limit
        out(end + 1, :) = L(k, :);
    end
end
end
