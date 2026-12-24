function r = enclose_leg(body1, body2, t1, t2, N, b, slice)
if nargin < 7
    slice = [1 1];
end
n = numel(t1.lo);
c1 = 0.5 * (t1.lo + t1.hi);
c2 = 0.5 * (t2.lo + t2.hi);
[box, state] = evaluate(body1, body2, t1, t2, N, b, slice);
[mid, state_mid] = evaluate(body1, body2, enclosure(c1), enclosure(c2), N, b, [1 1]);
e1 = t1 - enclosure(c1);
e2 = t2 - enclosure(c2);
r.state = state;
r.raw = box.raw;
centred = state == 1 & state_mid == 1 & slice(2) == 1;
names = {'out', 'in'};
for s = 1:2
    q = names{s};
    for k = 1:4
        w = box.(q){k}.v;
        f = mid.(q){k}.v + box.(q){k}.a .* e1 + box.(q){k}.b .* e2;
        m = meet(w, f);
        v = w;
        v.lo(centred) = m.lo(centred);
        v.hi(centred) = m.hi(centred);
        r.(q){k} = v;
    end
end
r.count = n;
r.rate_out = {box.out{4}.a, box.out{4}.b};
r.rate_in = {box.in{4}.a, box.in{4}.b};
end

function [r, state] = evaluate(body1, body2, t1, t2, N, b, slice)
mu = 132712440041.27942;
[R1, V1] = planet_jets(body1, t1, 1);
[R2, V2] = planet_jets(body2, t2, 2);
n = numel(t1.lo);
zero = enclosure(zeros(n, 1));
one = enclosure(ones(n, 1));
tof = enclosure_rate(t2 - t1, -one, one);
n1 = sqrt(square(R1{1}) + square(R1{2}) + square(R1{3}));
n2 = sqrt(square(R2{1}) + square(R2{2}) + square(R2{3}));
d = {R2{1} - R1{1}, R2{2} - R1{2}, R2{3} - R1{3}};
chord = sqrt(square(d{1}) + square(d{2}) + square(d{3}));
s = (n1 + n2 + chord) * enclosure(0.5);
h = {R1{2} * R2{3} - R1{3} * R2{2}, R1{3} * R2{1} - R1{1} * R2{3}, R1{1} * R2{2} - R1{2} * R2{1}};
product = n1 * n2;
cosine = (R1{1} * R2{1} + R1{2} * R2{2} + R1{3} * R2{3}) / product;
half = sqrt((enclosure(1) - cosine) * enclosure(0.5));
size_h = sqrt(square(h{1}) + square(h{2}) + square(h{3}));
crossing = has_zero(h{3}.v);
g = ones(n, 1);
g(h{3}.v.hi < 0) = -1;
signum = enclosure(g);
lambda = sqrt(product) * (size_h / product) * signum / (half * s * enclosure(2));
f = enclosure(1) - chord.v ./ s.v;
m = sqrt(f);
wide = enclosure(-m.hi, m.hi);
lv = lambda.v;
lv.lo(crossing) = wide.lo(crossing);
lv.hi(crossing) = wide.hi(crossing);
lv = meet(lv, enclosure(-m.hi, m.hi));
T = sqrt(enclosure(2 * mu * (1 - 1e-15), 2 * mu * (1 + 1e-15)) / (s * s * s)) * tof;
[X, state] = bracket_x(lv, T.v, N, b);
fold = state == 1 | state == 2;
if slice(2) > 1
    w = (X.hi - X.lo) / slice(2);
    a = X.lo + (slice(1) - 1) * w - 1e-15;
    X.hi(fold) = min(X.hi(fold), a(fold) + w(fold) + 3e-15);
    X.lo(fold) = max(X.lo(fold), a(fold));
end
u = 1 - square(X);
y = sqrt(1 - square(lv) .* u);
Tx = (3 * T.v .* X - 2 + 2 * lv .* square(lv) .* X ./ y) ./ u;
Tl = -(2 * square(lv) ./ y);
x = enclosure_rate(X, -((Tl .* lambda.a - T.a) ./ Tx), -((Tl .* lambda.b - T.b) ./ Tx));
L = enclosure_rate(lv, lambda.a, lambda.b);
Y = sqrt(enclosure(1) - square(L) * (enclosure(1) - square(x)));
gamma = sqrt(s * enclosure(mu * 0.5 * (1 - 1e-15), mu * 0.5 * (1 + 1e-15)));
rho = (n1 - n2) / chord;
sigma = sqrt(product) * half * enclosure(2) / chord;
ly = L * Y;
vr1 = gamma * ((ly - x) - rho * (ly + x)) / n1;
vr2 = -(gamma * ((ly - x) + rho * (ly + x)) / n2);
vt = gamma * sigma * (Y + L * x);
vt1 = vt / n1;
vt2 = vt / n2;
nh = {h{1} * signum / size_h, h{2} * signum / size_h, h{3} * signum / size_h};
steep = max(abs(h{3}.v.lo), abs(h{3}.v.hi));
flat = square(h{1}.v) + square(h{2}.v);
lift = steep ./ sqrt(flat.lo * (1 - 1e-14) + steep.^2) * (1 + 1e-14);
r.out = excess(vr1, vt1, R1, n1, nh, V1, crossing | state > 2, lift);
r.in = excess(vr2, vt2, R2, n2, nh, V2, crossing | state > 2, lift);
r.raw.radial = {vr1.v, vr2.v};
r.raw.along = {vt1.v, vt2.v};
r.raw.u = {values({R1{1} / n1, R1{2} / n1, R1{3} / n1}), values({R2{1} / n2, R2{2} / n2, R2{3} / n2})};
r.raw.planet = {values(V1), values(V2)};
r.raw.normal = values(nh);
r.raw.crossing = crossing;
state(state == 1 & crossing) = 4;
if any(~isfinite(zero.lo))
    error('enclose:input', 'Invalid dates.');
end
end

function v = values(q)
v = cell(1, 3);
for k = 1:3
    v{k} = q{k}.v;
end
end

function w = excess(vr, vt, R, n, h, V, free, lift)
u = {R{1} / n, R{2} / n, R{3} / n};
t = {h{2} * u{3} - h{3} * u{2}, h{3} * u{1} - h{1} * u{3}, h{1} * u{2} - h{2} * u{1}};
w = cell(1, 4);
for k = 1:3
    w{k} = vr * u{k} + vt * t{k} - V{k};
end
w{4} = sqrt(square(w{1}) + square(w{2}) + square(w{3}));
along = V{1}.v .* u{1}.v + V{2}.v .* u{2}.v + V{3}.v .* u{3}.v;
total = square(V{1}.v) + square(V{2}.v) + square(V{3}.v);
across = sqrt(meet(total - square(along), enclosure(zeros(size(total.lo)), inf(size(total.lo)))));
radial = square(vr.v - along);
gap = vt.v - across;
least = square(gap);
most = square(vt.v + across);
W = {u{2}.v .* V{3}.v - u{3}.v .* V{2}.v, u{3}.v .* V{1}.v - u{1}.v .* V{3}.v, u{1}.v .* V{2}.v - u{2}.v .* V{1}.v};
side = sqrt(square(W{1}) + square(W{2}));
q = (lift .* max(W{3}.hi, 0) + side.hi) * (1 + 1e-14);
tight = square(vt.v) + square(across) - 2 * enclosure(0, 1) .* enclosure(vt.v.hi) .* enclosure(q);
floor_value = enclosure(max(least.lo, tight.lo), least.hi);
low = sqrt(radial + floor_value);
high = sqrt(radial + most);
w{4}.v.lo(free) = low.lo(free);
w{4}.v.hi(free) = high.hi(free);
other = ~free;
w{4}.v.lo(other) = max(w{4}.v.lo(other), low.lo(other));
w{4}.v.hi(other) = min(w{4}.v.hi(other), high.hi(other));
for k = 1:3
    w{k}.v.lo(free) = -w{4}.v.hi(free);
    w{k}.v.hi(free) = w{4}.v.hi(free);
end
end
