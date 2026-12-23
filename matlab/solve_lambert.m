function [v1, v2] = solve_lambert(r1, r2, dt, mu)
    r1_mag = norm(r1);
    r2_mag = norm(r2);

    cross12 = cross(r1, r2);
    theta = acos(dot(r1,r2)/(r1_mag*r2_mag));

    if cross12(3) < 0
        theta = 2*pi - theta;
    end

    A = sin(theta) * sqrt(r1_mag*r2_mag/(1-cos(theta)));

    z = 0;
    ratio = 1;
    iter = 0;
    while abs(ratio) > 1e-6 && iter < 100
        y = r1_mag + r2_mag + A*(z*stumpC(z) - 1)/sqrt(stumpC(z));
        if A > 0 && y < 0
             while y < 0
                 z = z + 0.1;
                 y = r1_mag + r2_mag + A*(z*stumpC(z) - 1)/sqrt(stumpC(z));
             end
        end

        x_val = sqrt(y/stumpC(z));
        dt_guess = (x_val^3*stumpS(z) + A*sqrt(y))/sqrt(mu);

        ratio = (dt_guess - dt);

        step = (dt - dt_guess) / (sqrt(stumpC(z))*x_val^3 / 40);
        if isnan(step) || isinf(step), step = 0.1; end
        z = z + step;

        iter = iter + 1;
    end

    f = 1 - y/r1_mag;
    g = A*sqrt(y/mu);
    g_dot = 1 - y/r2_mag;

    v1 = (r2 - f*r1)/g;
    v2 = (g_dot*r2 - r1)/g;
end

function s = stumpS(z)
    if z > 0
        s = (sqrt(z) - sin(sqrt(z)))/(sqrt(z))^3;
    elseif z < 0
        s = (sinh(sqrt(-z)) - sqrt(-z))/(sqrt(-z))^3;
    else
        s = 1/6;
    end
end

function c = stumpC(z)
    if z > 0
        c = (1 - cos(sqrt(z)))/z;
    elseif z < 0
        c = (cosh(sqrt(-z)) - 1)/(-z);
    else
        c = 1/2;
    end
end
