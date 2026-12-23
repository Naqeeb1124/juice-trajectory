function main_juice
    clear; clc; close all;

    kernel_path = fullfile(fileparts(mfilename('fullpath')), '..', 'kernels');

    kernels = {'lsk/naif0012.tls', 'spk/de440.bsp', 'pck/pck00010.tpc', 'spk/jup365.bsp'};

    fprintf('Loading Kernels...\n');
    try
        cspice_kclear;
        for i = 1:length(kernels)
            fpath = fullfile(kernel_path, kernels{i});
            if exist(fpath, 'file')
                cspice_furnsh(fpath);
            else
                fprintf(2, 'Warning: Kernel not found: %s\n', kernels{i});
            end
        end
    catch
        error('SPICE setup failed. Ensure Mice is in your path.');
    end

    t0_str = '2023-04-14T12:14:00';
    t0_et  = cspice_str2et(t0_str);
    t0_days = t0_et/86400;

    x0 = [t0_days, 400, 400, 700, 1000];

    lb = [t0_days-5,  300, 300, 600,  800];
    ub = [t0_days+5,  500, 500, 900, 1400];

    fprintf('Solving for trajectory geometry...\n');
    options = optimoptions('fmincon', 'Display', 'iter', 'Algorithm', 'sqp', ...
        'StepTolerance', 1e-6, 'ConstraintTolerance', 1e-4);

    Objective = @(x) trajectory_physics(x);
    x_sol = fmincon(Objective, x0, [], [], [], [], lb, ub, [], options);

    fprintf('Rendering High-Fidelity Plot...\n');
    plot_esa_visuals(x_sol);
end

function J = trajectory_physics(x)
    t_launch = x(1) * 86400;
    dts      = x(2:end) * 86400;
    t_nodes  = cumsum([t_launch, dts]);

    bodies = [399, 299, 399, 399, 599];
    mu_sun = 1.32712440018e11;

    J = 0;

    r = zeros(3,5); v = zeros(3,5);
    for i = 1:5
        try
            st = cspice_spkezr(num2str(bodies(i)), t_nodes(i), 'ECLIPJ2000', 'NONE', 'SUN');
            r(:,i) = st(1:3); v(:,i) = st(4:6);
        catch
            J = 1e20; return;
        end
    end

    v_arr_prev = [0;0;0];

    for i = 1:4
        [v_dep, v_arr, ok] = solve_lambert(r(:,i), r(:,i+1), dts(i), mu_sun);

        if ~ok, J = 1e20; return; end

        if i > 1
            v_inf_in  = norm(v_arr_prev - v(:,i));
            v_inf_out = norm(v_dep      - v(:,i));
            J = J + 10 * abs(v_inf_in - v_inf_out);
        else
            v_inf_launch = norm(v_dep - v(:,1));
            J = J + v_inf_launch;
        end
        v_arr_prev = v_arr;
    end

    v_inf_jup = norm(v_arr_prev - v(:,end));
    J = J + v_inf_jup;
end

function plot_esa_visuals(x)
    t_launch = x(1)*86400; dts = x(2:end)*86400;
    t_nodes = cumsum([t_launch, dts]);
    bodies = [399, 299, 399, 399, 599];
    mu_sun = 1.32712440018e11;
    AU = 149597870.7;

    figure('Color','k','Position',[50 50 1200 900]);
    ax = axes('Color','k','XColor',[0.5 0.5 0.5],'YColor',[0.5 0.5 0.5],'ZColor',[0.5 0.5 0.5]);
    hold on; axis equal; grid on;
    ax.GridAlpha = 0.15;
    ax.LineWidth = 1.5;
    view(3);

    plot3(0,0,0,'p','MarkerFaceColor','y','MarkerSize',14,'MarkerEdgeColor','none');

    ref_bodies = [299, 399, 599];
    colors = {[0.9 0.9 0.5], [0.4 0.6 1], [1 0.6 0.4]};

    for k = 1:3
        T = 2*pi*sqrt((norm(get_pos(ref_bodies(k), t_launch)))^3/mu_sun);
        times = linspace(t_launch, t_launch+T, 300);
        pos = zeros(3,length(times));
        for j=1:300
            pos(:,j) = get_pos(ref_bodies(k), times(j));
        end
        plot3(pos(1,:), pos(2,:), pos(3,:), '-', 'Color', [colors{k} 0.3], 'LineWidth', 0.8);
    end

    for i = 1:4
        r1 = get_pos(bodies(i), t_nodes(i));
        r2 = get_pos(bodies(i+1), t_nodes(i+1));
        [v_dep, ~, ok] = solve_lambert(r1, r2, dts(i), mu_sun);

        if ok
            times = linspace(t_nodes(i), t_nodes(i+1), 100);
            elts = cspice_oscelt([r1; v_dep], t_nodes(i), mu_sun);
            path = zeros(3,100);
            for j=1:100
                st = cspice_conics(elts, times(j));
                path(:,j) = st(1:3);
            end
            plot3(path(1,:), path(2,:), path(3,:), 'w-', 'LineWidth', 2.0);

            c = colors{1};
            if bodies(i)==399, c=colors{2}; elseif bodies(i)==599, c=colors{3}; end
            plot3(r1(1), r1(2), r1(3), 'o', 'MarkerFaceColor', c, 'MarkerEdgeColor','w', 'MarkerSize', 6);
        end
    end

    r_jup = get_pos(599, t_nodes(end));
    plot3(r_jup(1), r_jup(2), r_jup(3), 'o', 'MarkerFaceColor', colors{3}, 'MarkerEdgeColor','w', 'MarkerSize', 12);
    text(r_jup(1)+0.5*AU, r_jup(2), r_jup(3), '  Jupiter Arrival', 'Color','w', 'FontSize',12);

    title('JUICE Trajectory Replica', 'Color','w', 'FontSize', 16);
    xlim([-7*AU, 7*AU]); ylim([-7*AU, 7*AU]); zlim([-2*AU, 2*AU]);
    set(gca, 'Clipping', 'off');
end

function r = get_pos(id, et)
    st = cspice_spkezr(num2str(id), et, 'ECLIPJ2000', 'NONE', 'SUN');
    r = st(1:3);
end

function [v1, v2, ok] = solve_lambert(r1, r2, dt, mu)
    [v1s, v2s, oks] = lambert_u(r1, r2, dt, mu, 0);
    [v1l, v2l, okl] = lambert_u(r1, r2, dt, mu, 1);

    if oks && okl
        if norm(v1s) < norm(v1l), v1=v1s; v2=v2s; else, v1=v1l; v2=v2l; end
        ok = true;
    elseif oks
        v1=v1s; v2=v2s; ok=true;
    else
        v1=v1l; v2=v2l; ok=true;
    end

    if ~oks && ~okl, v1=[NaN;NaN;NaN]; v2=v1; ok=false; end
end

function [v1, v2, ok] = lambert_u(r1, r2, dt, mu, longway)
    ok = false; v1=[0;0;0]; v2=v1;
    r1m = norm(r1); r2m = norm(r2);

    cos_theta = dot(r1,r2)/(r1m*r2m);
    theta = acos(max(min(cos_theta,1),-1));
    c_vec = cross(r1,r2);

    if c_vec(3) < 0, theta = 2*pi - theta; end
    if longway, theta = 2*pi - theta; end

    A = sin(theta) * sqrt(r1m*r2m/(1-cos(theta)));

    z_min = -4*pi^2; z_max = 4*pi^2;
    for i=1:60
        z = (z_min+z_max)/2;
        [S,C] = stumpff(z);
        y = r1m + r2m + A*(z*S - 1)/sqrt(C);

        if C>0 && y>0
            x = sqrt(y/C);
            t_guess = (x^3*S + A*sqrt(y))/sqrt(mu);
        else
            t_guess = NaN;
        end

        if isnan(t_guess) || t_guess < dt
            z_min = z;
        else
            z_max = z;
        end

        if abs(t_guess - dt) < 1e-1
            f = 1 - y/r1m;
            g = A*sqrt(y/mu);
            gdot = 1 - y/r2m;
            v1 = (r2 - f*r1)/g;
            v2 = (gdot*r2 - r1)/g;
            ok = true;
            return;
        end
    end
end

function [s, c] = stumpff(z)
    if z > 0.001
        s = (sqrt(z) - sin(sqrt(z)))/z^1.5;
        c = (1 - cos(sqrt(z)))/z;
    elseif z < -0.001
        sz = sqrt(-z);
        s = (sinh(sz) - sz)/sz^3;
        c = (cosh(sz) - 1)/(-z);
    else
        s = 1/6; c = 1/2;
    end
end
