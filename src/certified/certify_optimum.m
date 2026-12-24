function result = certify_optimum(p, upper, finest)
day = p.day;
h = p.first_step;
nl = 4;
cells = cell(1, nl);
for k = 1:nl
    [i, j, q] = ndgrid(0:p.span_days(k) / (h * p.scale(k)) - 1, 0:p.span_days(k + 1) / (h * p.scale(k + 1)) - 1, 1:size(p.legs{k}, 1));
    cells{k} = [i(:) j(:) q(:)];
end
history = zeros(0, 7);
clock = tic;
while true
    cost = cell(1, nl);
    data = cell(1, nl);
    for k = 1:nl
        [data{k}, cells{k}] = bound_leg(p, k, cells{k}, h * day);
        cost{k} = zeros(size(cells{k}, 1), 1);
    end
    cost{1} = p.leverage * data{1}.vo(:, 1);
    v = enclosure(data{4}.vi(:, 1), data{4}.vi(:, 2));
    s = sqrt(square(v) + enclosure(2 * p.mu(5)) / enclosure(p.jupiter_periapsis));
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
    full = cells;
    active = zeros(1, nl);
    for k = 1:nl
        total = F{k} + B{k} - cost{k};
        cells{k} = cells{k}(total <= upper + 1e-12, :);
        active(k) = size(cells{k}, 1);
    end
    history(end + 1, :) = [h lower toc(clock) active];
    if isfield(p, 'report') && p.report
        for k = 1:nl
            total = F{k} + B{k} - cost{k};
            [~, q] = min(total);
            e = full{k}(q, :);
            fprintf('  leg %d revs %d branch %d state %d start %s end %s out [%.3f %.3f] in [%.3f %.3f]\n', k, p.legs{k}(e(3), 1), p.legs{k}(e(3), 2), data{k}.state(q), cspice_et2utc(p.start(k) + e(1) * h * p.scale(k) * day, 'C', 0), cspice_et2utc(p.start(k + 1) + e(2) * h * p.scale(k + 1) * day, 'C', 0), data{k}.vo(q, :), data{k}.vi(q, :));
        end
    end
    fprintf('cell %.5f d  lower bound %.6f km/s  gap %.3f m/s  cells %s  %.0f s\n', h, lower, 1e3 * (upper - lower), mat2str(active), toc(clock));
    if h <= finest || any(active == 0) || sum(active) > 6e6
        break
    end
    h = h / 2;
    for k = 1:nl
        c = unique(cells{k}, 'rows');
        cells{k} = [2 * c(:, 1:2) c(:, 3); 2 * c(:, 1:2) + [1 0] c(:, 3); 2 * c(:, 1:2) + [0 1] c(:, 3); 2 * c(:, 1:2) + [1 1] c(:, 3)];
    end
end
result.history = history;
result.lower = history(end, 2);
result.upper = upper;
result.cells = cells;
result.step = h;
end

function [d, c] = bound_leg(p, k, c, h)
n = size(c, 1);
block = 20000;
m = ceil(n / block);
parts = cell(1, m);
legs = p.legs{k};
kept = cell(1, m);
parfor (q = 1:m, p.workers)
    e = c((q - 1) * block + 1:min(n, q * block), :);
    R = cell(1, size(legs, 1));
    C = R;
    for b = 1:size(legs, 1)
        s = e(e(:, 3) == b, :);
        if isempty(s)
            continue
        end
        [w, state, raw] = rows_of(p, k, s, h, legs(b, :), [1 1]);
        turn = max([width(raw.normal{1}) width(raw.normal{2}) width(raw.normal{3})], [], 2);
        tilt = h <= p.tilt_from * p.day & (state == 4 | (state == 1 & turn > p.tilt_width));
        fold = state == 2 | (state == 1 & h <= p.slice_from * p.day & w(:, 9) - w(:, 8) > p.slice_width & ~tilt);
        whole = w(fold, :);
        R{b} = w(~fold & ~tilt, :);
        C{b} = s(~fold & ~tilt, :);
        if any(tilt)
            f = s(tilt, :);
            [w, owner] = tilt_rows(select_rows(raw, tilt), w(tilt, :), find(p.bodies(k:k + 1) == 4, 1), p.tilt_cut, ceil(p.tilt_pieces * p.day / h));
            R{b} = [R{b}; w];
            C{b} = [C{b}; f(owner, :)];
        end
        if any(fold)
            pieces = 24;
            f = s(fold, :);
            for g = 1:pieces
                w = rows_of(p, k, f, h, legs(b, :), [g pieces]);
                w(:, 2:2:16) = max(w(:, 2:2:16), whole(:, 2:2:16));
                w(:, 3:2:17) = min(w(:, 3:2:17), whole(:, 3:2:17));
                R{b} = [R{b}; w];
                C{b} = [C{b}; f];
            end
        end
    end
    parts{q} = vertcat(R{:});
    kept{q} = vertcat(C{:});
end
R = vertcat(parts{:});
c = vertcat(kept{:});
keep = R(:, 1) > 0;
R = R(keep, :);
c = c(keep, :);
d.co = R(:, 2:7);
d.vo = R(:, 8:9);
d.ci = R(:, 10:15);
d.vi = R(:, 16:17);
d.state = R(:, 1);
end

function [w, state, raw] = rows_of(p, k, s, h, leg, slice)
a = h * p.scale(k);
b = h * p.scale(k + 1);
t1 = enclosure(p.start(k) + s(:, 1) * a, p.start(k) + (s(:, 1) + 1) * a);
t2 = enclosure(p.start(k + 1) + s(:, 2) * b, p.start(k + 1) + (s(:, 2) + 1) * b);
r = enclose_leg(p.bodies(k), p.bodies(k + 1), t1, t2, leg(1), leg(2), slice);
state = r.state;
raw = r.raw;
w = zeros(size(s, 1), 17);
w(:, 1) = state;
for g = 1:4
    w(:, 2 * g:2 * g + 1) = [r.out{g}.lo r.out{g}.hi];
    w(:, 8 + (2 * g:2 * g + 1)) = [r.in{g}.lo r.in{g}.hi];
end
loose = state == 3 | any(isnan(w), 2);
w(loose, [2 4 6 10 12 14]) = -Inf;
w(loose, [3 5 7 9 11 13 15 17]) = Inf;
w(loose, [8 16]) = 0;
end

function r = select_rows(r, k)
for q = 1:2
    r.radial{q} = pick(r.radial{q}, k);
    r.along{q} = pick(r.along{q}, k);
    for g = 1:3
        r.u{q}{g} = pick(r.u{q}{g}, k);
        r.planet{q}{g} = pick(r.planet{q}{g}, k);
    end
end
for g = 1:3
    r.normal{g} = pick(r.normal{g}, k);
end
r.crossing = r.crossing(k);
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
