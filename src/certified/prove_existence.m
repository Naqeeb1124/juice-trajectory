function r = prove_existence(p, t, revs)
radius = 1e-3;
r.proved = false;
for attempt = 1:12
    y = t(2:4).';
    Y = interval(y - radius, y + radius);
    [F, ~, value] = matching(p, t, interval(y), revs);
    [~, J, wide] = matching(p, t, Y, revs);
    M = zeros(3);
    for a = 1:3
        for b = 1:3
            M(a, b) = 0.5 * (J{a, b}.lo + J{a, b}.hi);
        end
    end
    C = inv(M);
    inside = true;
    K = cell(1, 3);
    for a = 1:3
        s = interval(0);
        for b = 1:3
            s = s - interval(C(a, b)) * F{b};
        end
        for b = 1:3
            g = interval(double(a == b));
            for c = 1:3
                g = g - interval(C(a, c)) * J{c, b};
            end
            s = s + g * interval(-radius, radius);
        end
        K{a} = s;
        inside = inside && s.lo > -radius && s.hi < radius;
    end
    if inside && wide.bend
        r.proved = true;
        r.radius_seconds = radius;
        r.shift = K;
        r.value = wide.cost;
        return
    end
    radius = radius * 4;
end
r.value = value.cost;
end

function [F, J, q] = matching(p, t, Y, revs)
T = {interval(t(1)), pick(Y, 1), pick(Y, 2), pick(Y, 3), interval(t(5))};
z = interval(0);
J = {z, z, z; z, z, z; z, z, z};
for k = 1:4
    e{k} = enclose_leg(p.bodies(k), p.bodies(k + 1), T{k}, T{k + 1}, revs(k, 1), revs(k, 2));
end
F = cell(1, 3);
q.bend = true;
for a = 1:3
    F{a} = e{a}.in{4} - e{a + 1}.out{4};
    J{a, a} = e{a}.rate_in{2} - e{a + 1}.rate_out{1};
    if a > 1
        J{a, a - 1} = e{a}.rate_in{1};
    end
    if a < 3
        J{a, a + 1} = -e{a + 1}.rate_out{2};
    end
    u = e{a}.in;
    w = e{a + 1}.out;
    c = (u{1} .* w{1} + u{2} .* w{2} + u{3} .* w{3}) / (u{4} .* w{4});
    s = interval(1) / (interval(1) + interval(p.periapsis(a + 1)) * square(u{4}) / interval(p.mu(a + 1)));
    limit = interval(1) - 2 * square(s);
    q.bend = q.bend && c.lo > limit.hi;
end
g = sqrt(square(e{4}.in{4}) + interval(2 * p.mu(5)) / interval(p.jupiter_periapsis));
q.cost = interval(p.leverage) * e{1}.out{4} + g;
end
