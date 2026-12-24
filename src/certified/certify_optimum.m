function result = certify_optimum(p, upper, finest)
day = p.day;
h = p.first_step;
nl = 4;
cells = cell(1, nl);
for k = 1:nl
    [i, j, q] = ndgrid(0:p.span_days(k) / h - 1, 0:p.span_days(k + 1) / h - 1, 1:size(p.legs{k}, 1));
    cells{k} = [i(:) j(:) q(:)];
end
history = zeros(0, 7);
clock = tic;
while true
    cost = cell(1, nl);
    data = cell(1, nl);
    for k = 1:nl
        [data{k}, keep] = bound_leg(p, k, cells{k}, h * day);
        cells{k} = cells{k}(keep, :);
        cost{k} = zeros(size(cells{k}, 1), 1);
    end
    cost{1} = p.leverage * data{1}.vo(:, 1);
    v = interval(data{4}.vi(:, 1), data{4}.vi(:, 2));
    s = sqrt(square(v) + interval(2 * p.mu(5)) / interval(p.jupiter_periapsis));
    cost{4} = s.lo;
    F = cell(1, nl);
    B = cell(1, nl);
    F{1} = cost{1};
    for k = 2:nl
        F{k} = sweep(p, k, cells{k - 1}, data{k - 1}, cells{k}, data{k}, F{k - 1}, true) + cost{k};
    end
    B{nl} = cost{nl};
    for k = nl - 1:-1:1
        B{k} = sweep(p, k + 1, cells{k}, data{k}, cells{k + 1}, data{k + 1}, B{k + 1}, false) + cost{k};
    end
    lower = min(F{nl}) - 1e-12;
    active = zeros(1, nl);
    for k = 1:nl
        total = F{k} + B{k} - cost{k};
        cells{k} = cells{k}(total <= upper + 1e-12, :);
        active(k) = size(cells{k}, 1);
    end
    history(end + 1, :) = [h lower toc(clock) active];
    fprintf('cell %.5f d  lower bound %.6f km/s  gap %.3f m/s  cells %s  %.0f s\n', h, lower, 1e3 * (upper - lower), mat2str(active), toc(clock));
    if h <= finest || any(active == 0) || sum(active) > 6e6
        break
    end
    h = h / 2;
    for k = 1:nl
        c = cells{k};
        cells{k} = [2 * c(:, 1:2) c(:, 3); 2 * c(:, 1:2) + [1 0] c(:, 3); 2 * c(:, 1:2) + [0 1] c(:, 3); 2 * c(:, 1:2) + [1 1] c(:, 3)];
    end
end
result.history = history;
result.lower = history(end, 2);
result.upper = upper;
result.cells = cells;
result.step = h;
end

function [d, keep] = bound_leg(p, k, c, h)
n = size(c, 1);
block = 20000;
m = ceil(n / block);
parts = cell(1, m);
legs = p.legs{k};
parfor (q = 1:m, p.workers)
    e = c((q - 1) * block + 1:min(n, q * block), :);
    R = zeros(size(e, 1), 17);
    for b = 1:size(legs, 1)
        s = find(e(:, 3) == b);
        if isempty(s)
            continue
        end
        t1 = interval(p.start(k) + e(s, 1) * h, p.start(k) + (e(s, 1) + 1) * h);
        t2 = interval(p.start(k + 1) + e(s, 2) * h, p.start(k + 1) + (e(s, 2) + 1) * h);
        r = enclose_leg(p.bodies(k), p.bodies(k + 1), t1, t2, legs(b, 1), legs(b, 2));
        w = zeros(numel(s), 17);
        w(:, 1) = r.state;
        for g = 1:4
            w(:, 2 * g:2 * g + 1) = [r.out{g}.lo r.out{g}.hi];
            w(:, 8 + (2 * g:2 * g + 1)) = [r.in{g}.lo r.in{g}.hi];
        end
        loose = r.state == 3 | any(isnan(w), 2);
        w(loose, [2 4 6 10 12 14]) = -Inf;
        w(loose, [3 5 7 9 11 13 15 17]) = Inf;
        w(loose, [8 16]) = 0;
        R(s, :) = w;
    end
    parts{q} = R;
end
R = vertcat(parts{:});
keep = R(:, 1) > 0;
R = R(keep, :);
d.co = R(:, 2:7);
d.vo = R(:, 8:9);
d.ci = R(:, 10:15);
d.vi = R(:, 16:17);
end

function best = sweep(p, k, left, L, right, D, value, forward)
if forward
    best = inf(size(right, 1), 1);
else
    best = inf(size(left, 1), 1);
end
[lj, lo] = sort(left(:, 2));
[rj, ro] = sort(right(:, 1));
joint = intersect(lj, rj);
[~, l1] = ismember(joint, lj);
[~, r1] = ismember(joint, rj);
lc = accumarray(lj + 1, 1, [max([lj; rj]) + 1 1]);
rc = accumarray(rj + 1, 1, [max([lj; rj]) + 1 1]);
rp = p.periapsis(k);
mu = p.mu(k);
for q = 1:numel(joint)
    a = lo(l1(q):l1(q) + lc(joint(q) + 1) - 1);
    b = ro(r1(q):r1(q) + rc(joint(q) + 1) - 1);
    if forward
        [~, s] = sort(L.vi(a, 1));
        a = a(s);
    end
    block = 4000;
    for z = 1:block:numel(b)
        e = b(z:min(end, z + block - 1)).';
        ok = L.vi(a, 1) <= D.vo(e, 2).' & L.vi(a, 2) >= D.vo(e, 1).';
        [ia, ib] = find(ok);
        if isempty(ia)
            continue
        end
        x = a(ia(:));
        y = e(ib(:)).';
        y = y(:);
        dot_hi = zeros(numel(x), 1);
        for g = 1:3
            u1 = L.ci(x, 2 * g - 1);
            u2 = L.ci(x, 2 * g);
            w1 = D.co(y, 2 * g - 1);
            w2 = D.co(y, 2 * g);
            t = max(max(u1 .* w1, u1 .* w2), max(u2 .* w1, u2 .* w2));
            t(isnan(t)) = Inf;
            dot_hi = dot_hi + t;
        end
        vlo = max(L.vi(x, 1), D.vo(y, 1));
        vhi = min(L.vi(x, 2), D.vo(y, 2));
        cos_hi = dot_hi ./ vlo.^2;
        neg = dot_hi < 0;
        cos_hi(neg) = dot_hi(neg) ./ vhi(neg).^2;
        s = 1 ./ (1 + rp * vlo.^2 / mu);
        good = ~(cos_hi < 1 - 2 * s.^2 - 1e-9);
        x = x(good);
        y = y(good);
        if isempty(x)
            continue
        end
        if forward
            t = accumarray(y, value(x), [numel(best) 1], @min, Inf);
        else
            t = accumarray(x, value(y), [numel(best) 1], @min, Inf);
        end
        best = min(best, t);
    end
end
end
