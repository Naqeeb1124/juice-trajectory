function [J, gradient] = juice_objective(x)
    t_launch = x(1);
    dts = x(2:end) * 86400;

    t_nodes = cumsum([t_launch, dts]);

    seq = [399, 299, 399, 399, 599];
    r_planets = zeros(3, 5);
    v_planets = zeros(3, 5);

    for i = 1:5
        st = cspice_spkezr(num2str(seq(i)), t_nodes(i), 'ECLIPJ2000', 'NONE', 'SUN');
        r_planets(:,i) = st(1:3);
        v_planets(:,i) = st(4:6);
    end

    total_dv = 0;
    v_arr_prev = [0;0;0];

    for i = 1:4
        r1 = r_planets(:,i);
        r2 = r_planets(:,i+1);
        dt = dts(i);
        mu = 1.32712440018e11;

        [v_dep, v_arr] = solve_lambert(r1, r2, dt, mu);
        if i == 1
            v_inf_launch = v_dep - v_planets(:,1);
            total_dv = total_dv + norm(v_inf_launch);
        else
            v_inf_in = v_arr_prev - v_planets(:,i);
            v_inf_out = v_dep - v_planets(:,i);

            dv_flyby = norm(v_inf_out - v_inf_in);
            total_dv = total_dv + dv_flyby;
        end

        v_arr_prev = v_arr;
    end

    v_inf_arr = v_arr_prev - v_planets(:,end);
    total_dv = total_dv + norm(v_inf_arr);

    J = total_dv;
end
