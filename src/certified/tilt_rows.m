function [W, owner] = tilt_rows(raw, whole, reference, cut, pieces)
m = size(whole, 1);
u = raw.u{reference};
a = 0.5 * (u{1}.lo + u{1}.hi);
b = 0.5 * (u{2}.lo + u{2}.hi);
size_c = sqrt(square(enclosure(a)) + square(enclosure(b)));
c = {enclosure(a) ./ size_c, enclosure(b) ./ size_c, enclosure(zeros(m, 1))};
p = {-c{2}, c{1}, enclosure(zeros(m, 1))};
away = sqrt(square(c{1} - u{1}) + square(c{2} - u{2}) + square(c{3} - u{3}));
e = min(away.hi, 0.5);
rho = sqrt(1 - square(enclosure(e)));
rho.hi = ones(m, 1);
outer = cut * (1 / cut).^((1:60) / 60);
outer(end) = 1;
edges = [-fliplr(outer), cut * linspace(-1, 1, pieces + 1), outer];
s = (raw.normal{1} .* p{1} + raw.normal{2} .* p{2}) ./ rho;
low = max(min(s.lo, 1), -1);
high = min(max(s.hi, -1), 1);
low(raw.crossing) = -1;
high(raw.crossing) = 1;
first = discretize(max(low ./ (1 + sqrt(1 - low.^2)) - 1e-9, -1), edges);
last = discretize(min(high ./ (1 + sqrt(1 - high.^2)) + 1e-9, 1), edges);
count = last - first + 1;
owner = reshape(repelem((1:m).', count), [], 1);
start = cumsum([1; count(1:end - 1)]);
g = (1:numel(owner)).' - start(owner) + first(owner);
t = enclosure(edges(g).', edges(g + 1).');
cosine = 2 ./ (square(t) + 1) - 1;
left = 2 * enclosure(t.lo) ./ (square(enclosure(t.lo)) + 1);
right = 2 * enclosure(t.hi) ./ (square(enclosure(t.hi)) + 1);
sine = enclosure(left.lo, right.hi);
rho = pick(rho, owner);
shift = enclosure(-e(owner), e(owner));
n = {shift .* pick(c{1}, owner) + rho .* sine .* pick(p{1}, owner), shift .* pick(c{2}, owner) + rho .* sine .* pick(p{2}, owner), rho .* cosine};
free = raw.crossing(owner);
keep = true(numel(owner), 1);
for k = 1:3
    q = meet(n{k}, pick(raw.normal{k}, owner));
    n{k}.lo(~free) = q.lo(~free);
    n{k}.hi(~free) = q.hi(~free);
    keep = keep & n{k}.lo <= n{k}.hi;
end
W = whole(owner, :);
for q = 1:2
    v = {pick(raw.u{q}{1}, owner), pick(raw.u{q}{2}, owner), pick(raw.u{q}{3}, owner)};
    across = n{1} .* v{1} + n{2} .* v{2} + n{3} .* v{3};
    keep = keep & has_zero(across);
    d = {n{2} .* v{3} - n{3} .* v{2}, n{3} .* v{1} - n{1} .* v{3}, n{1} .* v{2} - n{2} .* v{1}};
    total = enclosure(zeros(numel(owner), 1));
    column = 8 * (q - 1);
    for k = 1:3
        w = pick(raw.radial{q}, owner) .* v{k} + pick(raw.along{q}, owner) .* d{k} - pick(raw.planet{q}{k}, owner);
        W(:, column + 2 * k) = max(W(:, column + 2 * k), w.lo);
        W(:, column + 2 * k + 1) = min(W(:, column + 2 * k + 1), w.hi);
        total = total + square(enclosure(W(:, column + 2 * k), W(:, column + 2 * k + 1)));
        keep = keep & W(:, column + 2 * k) <= W(:, column + 2 * k + 1);
    end
    speed = sqrt(total);
    W(:, column + 8) = max(W(:, column + 8), speed.lo);
    W(:, column + 9) = min(W(:, column + 9), speed.hi);
    keep = keep & W(:, column + 8) <= W(:, column + 9);
end
W = W(keep, :);
owner = owner(keep);
end
