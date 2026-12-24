function replay_flight(source, video_file, frame_limit)
root = setup_project();
load_kernels();
S = load(fullfile(root, 'build', source));
r = S.r;
flight = make_flight_plan();
AU = 149597870.7;
day = 86400;
t_record = r.record(:, 1);
track = r.record(:, 2:4) / AU;
fine_t = r.flyby(:, 1);
fine_y = r.flyby(:, 2:7);
[fine_t, k] = unique(fine_t);
fine_y = fine_y(k, :);
events = [flight.target_time(1:4) - flight.epoch, flight.target_time(5) - flight.epoch];
centres = [4 3 4 4 7];
titles = {'Moon and Earth, August 2024', 'Venus, August 2025', 'Earth, September 2026', 'Earth, January 2029', 'Jupiter, August 2031'};
spans = [2.2 0.3 0.2 0.2 3];
views = [4.6e5 7e4 7e4 7e4 3e6];
frames = [];
slow = [];
last = 0;
for e = 1:5
    shift = (e == 1) * 0.5;
    a = events(e) + (shift - spans(e)) * day;
    b = min(events(e) + (shift + spans(e)) * day, t_record(end));
    cruise = last:5 * day:a;
    near = linspace(a, b, 110 + 60 * (e == 1));
    frames = [frames cruise near];
    slow = [slow zeros(size(cruise)) e * ones(size(near))];
    last = b;
end
if nargin > 2 && ~isempty(frame_limit)
    pick = unique(round(linspace(1, numel(frames), frame_limit)));
else
    pick = 1:numel(frames);
end
ink = [0.93 0.94 0.96];
dim = [0.55 0.58 0.64];
gold = [1 0.78 0.30];
blue = [0.38 0.68 1];
back = [0.035 0.045 0.075];
f = figure('Visible', 'off', 'Color', back, 'Position', [50 50 1280 720], 'InvertHardcopy', 'off');
main = axes(f, 'Position', [-0.04 -0.06 0.72 0.98], 'Color', back);
closeup = axes(f, 'Position', [0.655 0.47 0.32 0.41], 'Color', back);
axis(closeup, 'off');
fuel = axes(f, 'Position', [0.70 0.285 0.275 0.115], 'Color', back);
quality = axes(f, 'Position', [0.70 0.085 0.275 0.115], 'Color', back);
bodies = [2 3 4 6 7];
colours = [0.62 0.58 0.55; 0.93 0.78 0.52; 0.38 0.68 1; 0.92 0.45 0.32; 0.88 0.70 0.52];
names = {'Mercury', 'Venus', 'Earth', 'Mars', 'Jupiter'};
periods = [88 225 365.3 687 4333];
hold(main, 'on');
for b = 1:5
    s = linspace(0, periods(b), 260) * day;
    q = zeros(3, numel(s));
    for i = 1:numel(s)
        q(:, i) = sun_position(flight.epoch + s(i), bodies(b));
    end
    orbit(b) = plot3(main, q(1, :) / AU, q(2, :) / AU, q(3, :) / AU, 'Color', [colours(b, :) 0.35], 'LineWidth', 0.8);
    planet(b) = plot3(main, 0, 0, 0, 'o', 'MarkerFaceColor', colours(b, :), 'MarkerEdgeColor', 'none', 'MarkerSize', 6 + 4 * (b == 5));
    label(b) = text(main, 0, 0, 0, ['  ' names{b}], 'Color', colours(b, :), 'FontSize', 9);
end
plot3(main, 0, 0, 0, 'o', 'MarkerFaceColor', [1 0.86 0.35], 'MarkerEdgeColor', 'none', 'MarkerSize', 11);
path = plot3(main, 0, 0, 0, '-', 'Color', ink, 'LineWidth', 1.4);
craft = plot3(main, 0, 0, 0, 'o', 'MarkerFaceColor', gold, 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
burns = r.burns(vecnorm(r.burns(:, 3:5), 2, 2) > 5e-4, :);
marks = plot3(main, nan, nan, nan, 'x', 'Color', [1 0.42 0.42], 'MarkerSize', 7, 'LineWidth', 1.4);
axis(main, 'equal', 'off');
set(main, 'Clipping', 'off');
view(main, -20, 58);
heading = annotation(f, 'textbox', [0.02 0.90 0.6 0.08], 'String', '', 'Color', ink, 'EdgeColor', 'none', 'FontSize', 20, 'FontWeight', 'bold');
status = annotation(f, 'textbox', [0.02 0.855 0.6 0.05], 'String', '', 'Color', dim, 'EdgeColor', 'none', 'FontSize', 12);
corner = annotation(f, 'textbox', [0.65 0.89 0.33 0.06], 'String', '', 'Color', ink, 'EdgeColor', 'none', 'FontSize', 13);
days = t_record / day;
line_style = {'Color', gold, 'LineWidth', 1.5};
used = plot(fuel, nan, nan, line_style{:});
style_axes(fuel, dim, [0 days(end)], [0 1.1e3 * max(r.record(:, 8))], 'delta-v used (m/s)');
sigma = semilogy(quality, nan, nan, 'Color', blue, 'LineWidth', 1.2);
style_axes(quality, dim, [0 days(end)], [1e-2 1e4], 'position uncertainty (km)');
set(quality, 'YScale', 'log', 'YTick', [1e-2 1 1e2 1e4]);
xlabel(quality, 'days since launch', 'Color', dim);
if ~isempty(video_file)
    writer = VideoWriter(video_file, 'MPEG-4');
    writer.FrameRate = 30;
    writer.Quality = 92;
    open(writer);
end
shown = -1;
for n = pick
    t = frames(n);
    et = flight.epoch + t;
    past = t_record <= t;
    now = spacecraft(t, t_record, r.record(:, 2:7), fine_t, fine_y, flight);
    set(path, 'XData', [track(past, 1); now(1) / AU], 'YData', [track(past, 2); now(2) / AU], 'ZData', [track(past, 3); now(3) / AU]);
    set(craft, 'XData', now(1) / AU, 'YData', now(2) / AU, 'ZData', now(3) / AU);
    for b = 1:5
        q = sun_position(et, bodies(b)) / AU;
        set(planet(b), 'XData', q(1), 'YData', q(2), 'ZData', q(3));
        set(label(b), 'Position', q);
    end
    done = burns(burns(:, 1) <= t, 1);
    m = interp1(t_record, track, done);
    if ~isempty(done)
        set(marks, 'XData', m(:, 1), 'YData', m(:, 2), 'ZData', m(:, 3));
    end
    reach = max([1.75; 1.08 * vecnorm(track(past, :), 2, 2); 1.08 * norm(now(1:3)) / AU]);
    set([orbit(5) planet(5) label(5)], 'Visible', matlab.lang.OnOffSwitchState(reach > 3.2));
    xlim(main, [-reach reach]);
    ylim(main, [-reach reach]);
    zlim(main, [-reach reach] * 0.4);
    view(main, -20 + 25 * t / t_record(end), 58);
    heading.String = 'JUICE flown in Simulink, all errors on';
    status.String = sprintf('%s     day %.0f     %.2f AU from the Sun', cspice_et2utc(et, 'C', 0), t / day, norm(now(1:3)) / AU);
    set(used, 'XData', days(past), 'YData', 1e3 * r.record(past, 8));
    set(sigma, 'XData', days(past), 'YData', max(r.record(past, 22), 1e-2));
    e = slow(n);
    if e == 0
        e = find(events > t, 1);
        if isempty(e)
            e = 5;
        end
        corner.String = sprintf('Next: %s, in %.0f days', titles{e}, max(0, (events(e) - t) / day));
        if shown ~= -e
            cla(closeup);
            axis(closeup, 'off');
            shown = -e;
        end
    else
        if shown ~= e
            cla(closeup);
            hold(closeup, 'on');
            axis(closeup, 'equal', 'off');
            c = centres(e);
            window = fine_t > events(e) - 8 * day & fine_t < events(e) + 8 * day;
            ft = fine_t(window);
            local = zeros(numel(ft), 3);
            for i = 1:numel(ft)
                local(i, :) = fine_y(find(fine_t == ft(i), 1), 1:3) - sun_position(flight.epoch + ft(i), c).';
            end
            w = views(e);
            plane = local_plane(local, w);
            flat = local * plane;
            angle = linspace(0, 2 * pi, 90);
            body_colour = colours(bodies == c, :);
            patch(closeup, flight.radius(c) * cos(angle), flight.radius(c) * sin(angle), body_colour, 'EdgeColor', 'none');
            plot(closeup, flat(:, 1), flat(:, 2), '-', 'Color', [dim 0.5], 'LineWidth', 0.8);
            trail = plot(closeup, nan, nan, '-', 'Color', ink, 'LineWidth', 1.6);
            dot_now = plot(closeup, nan, nan, 'o', 'MarkerFaceColor', gold, 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
            if e == 1
                moon = patch(closeup, 0, 0, [0.80 0.80 0.80], 'EdgeColor', 'none');
            end
            xlim(closeup, [-w w]);
            ylim(closeup, [-w w] * 0.75);
            shown = e;
        end
        p = (now(1:3) - sun_position(et, c)).';
        q = p * plane;
        set(dot_now, 'XData', q(1), 'YData', q(2));
        set(trail, 'XData', [flat(ft <= t, 1); q(1)], 'YData', [flat(ft <= t, 2); q(2)]);
        extra = '';
        if e == 1
            z = (sun_position(et, 5) - sun_position(et, 4)).' * plane;
            set(moon, 'XData', z(1) + 5000 * cos(angle), 'YData', z(2) + 5000 * sin(angle));
            d = norm(now(1:3) - sun_position(et, 5)) - flight.radius(5);
            extra = sprintf('   Moon %.0f km', d);
        end
        corner.String = sprintf('%s   altitude %.0f km%s', titles{e}, norm(p) - flight.radius(c), extra);
    end
    drawnow;
    image = getframe(f);
    if ~isempty(video_file)
        writeVideo(writer, image);
    else
        imwrite(image.cdata, fullfile(root, 'build', sprintf('replay_%04d.png', n)));
    end
end
if ~isempty(video_file)
    close(writer);
end
close(f);
fprintf('%d frames\n', numel(pick));
end

function style_axes(a, colour, x, y, name)
set(a, 'XColor', colour, 'YColor', colour, 'Box', 'off', 'FontSize', 9, 'NextPlot', 'add', 'Color', 'none', 'TickDir', 'out');
xlim(a, x);
ylim(a, y);
title(a, name, 'Color', colour, 'FontSize', 10, 'FontWeight', 'normal');
end

function p = sun_position(t, b)
p = ephemeris_mex(t, b) - ephemeris_mex(t, 1);
end

function y = spacecraft(t, ta, A, tb, B, flight)
[da, i] = min(abs(ta - t));
[db, j] = min(abs(tb - t));
if db < da
    t0 = tb(j);
    y0 = B(j, :).';
else
    t0 = ta(i);
    y0 = A(i, :).';
end
y = y0;
if abs(t - t0) > 1e-3
    [~, y] = propagate_nbody_mex(flight.epoch + t0, y0, flight.epoch + t, 1, flight.force_options, 1e-11, 1e-5, 0);
end
end

function P = local_plane(X, w)
near = X(vecnorm(X, 2, 2) < 2 * w, :);
[~, i] = min(vecnorm(near, 2, 2));
u = near(i, :).' / norm(near(i, :));
d = near(min(i + 1, end), :).' - near(max(i - 1, 1), :).';
v = d - dot(d, u) * u;
v = v / norm(v);
P = [v u];
end
