function main_juice_esa_truth_final
    clear; clc; close all;

    root_path = fullfile(fileparts(mfilename('fullpath')), '..', 'kernels');

    file_lsk   = fullfile(root_path, 'lsk', 'naif0012.tls');
    file_pck   = fullfile(root_path, 'pck', 'pck00011.tpc');
    file_plan  = fullfile(root_path, 'spk', 'de432s.bsp');

    file_juice = fullfile(root_path, 'spk', 'juice_orbc_000100_230414_310721_v01.bsp');

    fprintf('Loading Kernels...\n');
    cspice_kclear;

    files = {file_lsk, file_pck, file_plan, file_juice};
    for i = 1:length(files)
        if exist(files{i}, 'file')
            cspice_furnsh(files{i});
            fprintf('  [OK] Loaded: %s\n', files{i});
        else
            error('  [MISSING] File not found: %s', files{i});
        end
    end

    t_start = '2023-04-14T12:15:00';
    t_end   = '2031-07-20T00:00:00';

    try
        et0 = cspice_str2et(t_start);
        et1 = cspice_str2et(t_end);
    catch
        error('Time conversion failed. Check that naif0012.tls loaded correctly.');
    end

    times = linspace(et0, et1, 5000);

    fprintf('Extracting trajectory data...\n');
    pos_juice = zeros(3, length(times));

    for i = 1:length(times)
        try
            st = cspice_spkezr('-28', times(i), 'ECLIPJ2000', 'NONE', 'SUN');
            pos_juice(:,i) = st(1:3);
        catch
            pos_juice(:,i) = [NaN;NaN;NaN];
        end
    end

    AU = 149597870.7;

    figure('Color','k','Position',[100 100 1200 900]);
    ax = axes('Color','k','XColor','w','YColor','w','ZColor','w');
    hold on; axis equal; grid on; view(2);
    ax.GridAlpha = 0.2;

    plot3(0,0,0,'p','MarkerFaceColor','y','MarkerSize',18,'MarkerEdgeColor','none');

    plot3(pos_juice(1,:), pos_juice(2,:), pos_juice(3,:), 'w-', 'LineWidth', 1.5);

    planet_ids = [399, 299, 5];
    colors = {[0.2 0.6 1], [0.8 0.8 0.5], [1 0.6 0.4]};

    for k = 1:3
        try
            draw_orbit(planet_ids(k), et0, et1, colors{k});
        catch
            fprintf('Warning: Could not plot orbit for body %d (maybe missing in de432s?)\n', planet_ids(k));
        end
    end

    plot3(pos_juice(1,1), pos_juice(2,1), pos_juice(3,1), '^', 'MarkerFaceColor','g', 'MarkerSize', 10);
    plot3(pos_juice(1,end), pos_juice(2,end), pos_juice(3,end), 's', 'MarkerFaceColor','r', 'MarkerSize', 10);

    title('JUICE Trajectory (Official ESA Data)', 'Color','w', 'FontSize', 16);
    xlabel('km'); ylabel('km');
end

function draw_orbit(id, et0, et1, color)
    times = linspace(et0, et1, 500);
    pos = zeros(3,500);
    for i=1:500
        st = cspice_spkezr(num2str(id), times(i), 'ECLIPJ2000', 'NONE', 'SUN');
        pos(:,i) = st(1:3);
    end
    plot3(pos(1,:), pos(2,:), pos(3,:), '-', 'Color', [color, 0.4], 'LineWidth', 1);
end
