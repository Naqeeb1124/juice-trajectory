classdef interval
    properties
        lo
        hi
    end
    methods
        function s = interval(a, b)
            if nargin == 0
                s.lo = [];
                s.hi = [];
            elseif isa(a, 'interval')
                s = a;
            else
                if nargin == 1
                    b = a;
                end
                s.lo = a;
                s.hi = b;
            end
        end
        function r = plus(a, b)
            a = interval(a);
            b = interval(b);
            r = outward(a.lo + b.lo, a.hi + b.hi);
        end
        function r = minus(a, b)
            a = interval(a);
            b = interval(b);
            r = outward(a.lo - b.hi, a.hi - b.lo);
        end
        function r = uminus(a)
            r = interval(-a.hi, -a.lo);
        end
        function r = times(a, b)
            a = interval(a);
            b = interval(b);
            p = a.lo .* b.lo;
            q = a.lo .* b.hi;
            s = a.hi .* b.lo;
            t = a.hi .* b.hi;
            r = outward(min(min(p, q), min(s, t)), max(max(p, q), max(s, t)));
        end
        function r = mtimes(a, b)
            r = times(a, b);
        end
        function r = rdivide(a, b)
            b = interval(b);
            i = outward(1 ./ b.hi, 1 ./ b.lo);
            bad = b.lo <= 0 & b.hi >= 0;
            i.lo(bad) = -Inf;
            i.hi(bad) = Inf;
            r = times(a, i);
        end
        function r = mrdivide(a, b)
            r = rdivide(a, b);
        end
        function r = square(a)
            m = max(abs(a.lo), abs(a.hi));
            n = min(abs(a.lo), abs(a.hi));
            n(a.lo <= 0 & a.hi >= 0) = 0;
            r = outward(n .* n, m .* m);
            r.lo = max(r.lo, 0);
        end
        function r = sqrt(a)
            r = outward(sqrt(max(a.lo, 0)), sqrt(max(a.hi, 0)));
            r.lo = max(r.lo, 0);
        end
        function r = atan(a)
            p = atan_point(a.lo);
            q = atan_point(a.hi);
            r = interval(p.lo, q.hi);
        end
        function r = meet(a, b)
            r = interval(max(a.lo, b.lo), min(a.hi, b.hi));
        end
        function r = pick(a, k)
            r = interval(a.lo(k), a.hi(k));
        end
        function c = has_zero(a)
            c = a.lo <= 0 & a.hi >= 0;
        end
        function w = width(a)
            w = a.hi - a.lo;
        end
    end
end

function r = outward(lo, hi)
lo(isnan(lo)) = -Inf;
hi(isnan(hi)) = Inf;
r = interval(lo - eps * abs(lo) - realmin, hi + eps * abs(hi) + realmin);
end

function r = atan_point(x)
y = interval(x);
for k = 1:3
    y = y ./ (sqrt(square(y) + 1) + 1);
end
z = square(y);
s = interval(zeros(size(x)));
for k = 12:-1:0
    s = interval((-1)^k) ./ interval(2 * k + 1) + z .* s;
end
r = y .* s;
rest = 0.21^27 / 27;
r = 8 * interval(r.lo - rest, r.hi + rest);
end
