function main_juice_animation
    clear; clc; close all;

    root_path = fullfile(fileparts(mfilename('fullpath')), '..', 'kernels');

    file_lsk   = fullfile(root_path, 'lsk', 'naif0012.tls');
    file_pck   = fullfile(root_path, 'pck', 'pck00011.tpc');
    file_plan  = fullfile(root_path, 'spk', 'de432s.bsp');
    file_juice = fullfile(root_path, 'spk', 'juice_orbc_000100_230414_310721_v01.bsp');

    cspice_kclear;
    if exist(file_lsk, 'file'), cspice_furnsh(file_lsk); end
    if exist(file_pck, 'file'), cspice_furnsh(file_pck); end
    if exist(file_plan, 'file'), cspice_furnsh(file_plan); end
    if exist(file_juice, 'file'), cspice_furnsh(file_juice); end

    t_start = '2023-04-14T12:15:00';
    t_end   = '2031-07-20T00:00:00';
    et0 = cspice_str2et(t_start);
    et1 = cspice_str2et(t_end);

    num_frames = 2000;
    times = linspace(et0, et1, num_frames);

    p_ids = [199, 299, 399, 499, 5, 6, 7, 8];
    p_colors = [0.7 0.7 0.7; 0.9 0.9 0.6; 0.2 0.6 1; 1 0.4 0.4; 1 0.7 0.5; 0.9 0.8 0.5; 0.5 0.9 0.9; 0.3 0.3 0.9];

    pos_juice = zeros(3, num_frames);
    pos_planets = zeros(3, num_frames, length(p_ids));

    for i = 1:num_frames
        try
            st = cspice_spkezr('-28', times(i), 'ECLIPJ2000', 'NONE', 'SUN');
            pos_juice(:,i) = st(1:3);
        catch
            pos_juice(:,i) = [NaN;NaN;NaN];
        end

        for k = 1:length(p_ids)
            try
                st_p = cspice_spkezr(num2str(p_ids(k)), times(i), 'ECLIPJ2000', 'NONE', 'SUN');
                pos_planets(:,i,k) = st_p(1:3);
            catch
                pos_planets(:,i,k) = [NaN;NaN;NaN];
            end
        end
    end

    f = figure('Color','k','Position',[50 50 1400 900]);
    ax = axes('Parent',f, 'Color','k','XColor','w','YColor','w','ZColor','w');
    hold on; axis equal; grid on; view(2);
    ax.GridAlpha = 0.2;
    xlim([-1.2e9, 1.2e9]); ylim([-1.2e9, 1.2e9]);

    plot3(0,0,0,'p','MarkerFaceColor','y','MarkerSize',14,'MarkerEdgeColor','none');

    for k = 1:length(p_ids)
        try
            draw_orbit(p_ids(k), et0, et1, p_colors(k,:));
        catch
        end
    end

    h_trail = plot3(NaN, NaN, NaN, 'w-', 'LineWidth', 0.5);
    h_sc = plot3(NaN, NaN, NaN, 'o', 'MarkerFaceColor', 'm', 'MarkerEdgeColor', 'w', 'MarkerSize', 6);

    h_planets = gobjects(1, length(p_ids));
    for k = 1:length(p_ids)
        h_planets(k) = plot3(NaN, NaN, NaN, 'o', 'MarkerFaceColor', p_colors(k,:), 'MarkerEdgeColor', 'none', 'MarkerSize', 6);
    end

    h_title = title('', 'Color', 'w', 'FontSize', 14);

    gui.speed = 1;
    gui.playing = true;
    gui.idx = 1;
    gui.direction = 1;

    uicontrol('String','<< Rev', 'Position',[20 20 60 30], 'Callback', @(~,~) set_dir(-1));
    uicontrol('String','Pause/Play', 'Position',[90 20 80 30], 'Callback', @(~,~) toggle_play());
    uicontrol('String','Fwd >>', 'Position',[180 20 60 30], 'Callback', @(~,~) set_dir(1));
    uicontrol('String','Speed -', 'Position',[260 20 60 30], 'Callback', @(~,~) change_speed(0.5));
    uicontrol('String','Speed +', 'Position',[330 20 60 30], 'Callback', @(~,~) change_speed(2.0));

    function set_dir(d)
        gui.direction = d;
        gui.playing = true;
    end

    function toggle_play()
        gui.playing = ~gui.playing;
    end

    function change_speed(factor)
        gui.speed = gui.speed * factor;
        if gui.speed < 1, gui.speed = 1; end
    end

    while ishandle(f)
        if gui.playing
            gui.idx = gui.idx + (gui.direction * gui.speed);

            if gui.idx < 1, gui.idx = 1; gui.direction = 1; end
            if gui.idx > num_frames, gui.idx = num_frames; gui.playing = false; end

            curr = round(gui.idx);

            set(h_sc, 'XData', pos_juice(1,curr), 'YData', pos_juice(2,curr), 'ZData', pos_juice(3,curr));
            set(h_trail, 'XData', pos_juice(1,1:curr), 'YData', pos_juice(2,1:curr), 'ZData', pos_juice(3,1:curr));

            for k = 1:length(p_ids)
                set(h_planets(k), 'XData', pos_planets(1,curr,k), ...
                                  'YData', pos_planets(2,curr,k), ...
                                  'ZData', pos_planets(3,curr,k));
            end

            current_date = cspice_et2utc(times(curr), 'C', 0);
            set(h_title, 'String', sprintf('JUICE Mission - %s', current_date));
        end
        drawnow;
    end
end

function draw_orbit(id, et0, et1, color)
    times = linspace(et0, et1, 300);
    pos = zeros(3,300);
    for i=1:300
        try
            st = cspice_spkezr(num2str(id), times(i), 'ECLIPJ2000', 'NONE', 'SUN');
            pos(:,i) = st(1:3);
        catch
            return
        end
    end
    plot3(pos(1,:), pos(2,:), pos(3,:), '-', 'Color', [color, 0.25], 'LineWidth', 0.5);
end
