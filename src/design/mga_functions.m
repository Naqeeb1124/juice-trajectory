function m = mga_functions(p)
E = load('ephemeris.mat', 'mu', 'radius');
last_z = [];
last = [];
m.objective = @objective;
m.constraints = @constraints;

    function s = evaluate(z)
        if isempty(last_z) || ~isequal(z, last_z)
            last = mga_solution(z, p);
            last_z = z;
        end
        s = last;
    end

    function f = objective(z)
        s = evaluate(z);
        d = s.dv_norm(:);
        f = sum(sqrt(d.^2 + 1e-8)) + p.joi_weight * s.joi;
    end

    function [c, ceq] = constraints(z)
        s = evaluate(z);
        nb = numel(p.sequence);
        first = 2;
        ceq = zeros(0, 1);
        c = [norm(s.launch_vinf) - p.launch_vinf_max;
            (s.launch_declination - p.declination(2)) / 10;
            (p.declination(1) - s.launch_declination) / 10;
            p.perihelion_min - s.perihelion_by_arc(:);
            (2 * p.night - 1) * dot(s.launch_vinf, s.states(1:3, 1)) / norm(s.states(1:3, 1))];
        if p.lega
            first = 3;
            ceq = [s.lega.residual; s.lega.time_residual];
            c(end + 1) = (p.min_altitude(2) - s.altitude(2)) / 5000;
        end
        for k = first:nb - 1
            b = p.sequence(k);
            v2 = s.vinf_in(k) * s.vinf_out(k);
            limit = 2 * asin(1 / (1 + (E.radius(b) + p.min_altitude(k)) * v2 / E.mu(b)));
            ceq(end + 1, 1) = s.vinf_out(k) - s.vinf_in(k);
            c(end + 1, 1) = s.turn(k) - limit;
        end
        c(end + 1, 1) = norm(s.arrival_vinf) - p.arrival_vinf_max;
    end
end
