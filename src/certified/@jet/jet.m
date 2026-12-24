classdef (InferiorClasses = {?interval}) jet
    properties
        v
        a
        b
    end
    methods
        function s = jet(v, a, b)
            s.v = v;
            s.a = a;
            s.b = b;
        end
        function r = plus(p, q)
            [p, q] = pair(p, q);
            r = jet(p.v + q.v, p.a + q.a, p.b + q.b);
        end
        function r = minus(p, q)
            [p, q] = pair(p, q);
            r = jet(p.v - q.v, p.a - q.a, p.b - q.b);
        end
        function r = uminus(p)
            r = jet(-p.v, -p.a, -p.b);
        end
        function r = times(p, q)
            [p, q] = pair(p, q);
            r = jet(p.v .* q.v, p.a .* q.v + p.v .* q.a, p.b .* q.v + p.v .* q.b);
        end
        function r = mtimes(p, q)
            r = times(p, q);
        end
        function r = rdivide(p, q)
            [p, q] = pair(p, q);
            i = interval(1) ./ q.v;
            w = p.v .* i;
            r = jet(w, (p.a - w .* q.a) .* i, (p.b - w .* q.b) .* i);
        end
        function r = mrdivide(p, q)
            r = rdivide(p, q);
        end
        function r = square(p)
            r = jet(square(p.v), 2 * p.v .* p.a, 2 * p.v .* p.b);
        end
        function r = sqrt(p)
            w = sqrt(p.v);
            h = interval(0.5) ./ w;
            r = jet(w, h .* p.a, h .* p.b);
        end
    end
end

function [p, q] = pair(p, q)
if ~isa(p, 'jet')
    p = lift(p, q);
elseif ~isa(q, 'jet')
    q = lift(q, p);
end
end

function r = lift(c, like)
z = interval(zeros(size(like.v.lo)));
r = jet(interval(c) + z, z, z);
end
