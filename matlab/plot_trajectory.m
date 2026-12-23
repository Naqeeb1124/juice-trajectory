function plot_trajectory(x)
    t_launch = x(1);
    dts = x(2:end) * 86400;
    t_nodes = cumsum([t_launch, dts]);

    figure('Color','k', 'Position', [100 100 1000 700]);
    hold on; axis equal; grid on;
    set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'ZColor', 'w');
    xlabel('X (km)'); ylabel('Y (km)'); zlabel('Z (km)');
    title(['JUICE Trajectory (Delta V: ' num2str(juice_objective(x), '%.2f') ' km/s)'], 'Color', 'w');

    colors = {'b', [0.8 0.8 0], 'b', 'b', [1 0.5 0]};
    seq = [399, 299, 399, 399, 599];

    mu = 1.32712440018e11;

    for i = 1:4
        [st1, ~] = cspice_spkezr(num2str(seq(i)), t_nodes(i), 'ECLIPJ2000', 'NONE', 'SUN');
        [st2, ~] = cspice_spkezr(num2str(seq(i+1)), t_nodes(i+1), 'ECLIPJ2000', 'NONE', 'SUN');

        plot3(st1(1), st1(2), st1(3), 'o', 'MarkerSize', 8, 'MarkerFaceColor', colors{i}, 'MarkerEdgeColor', 'w');

        if i==4
            plot3(st2(1), st2(2), st2(3), 'o', 'MarkerSize', 12, 'MarkerFaceColor', colors{5}, 'MarkerEdgeColor', 'w');
        end

        [v_dep, ~] = solve_lambert(st1(1:3), st2(1:3), dts(i), mu);

        tspan = [0, dts(i)];
        y0 = [st1(1:3); v_dep];
        options = odeset('RelTol', 1e-6, 'AbsTol', 1e-6);

        [~, Y] = ode45(@(t,y) sys_newton(t, y, mu), tspan, y0, options);

        plot3(Y(:,1), Y(:,2), Y(:,3), 'w-', 'LineWidth', 1.5);
    end

    plot3(0,0,0, 'p', 'MarkerSize', 20, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'r');

    view(3);
end

function dydt = sys_newton(~, y, mu)
    r = y(1:3);
    v = y(4:6);
    r_norm = norm(r);

    dydt = zeros(6,1);
    dydt(1:3) = v;
    dydt(4:6) = -mu * r / r_norm^3;
end
