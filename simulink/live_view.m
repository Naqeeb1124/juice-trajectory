function live_view(elapsed, state, estimate, bodies, distance, phase, total_dv, sigma, flight)
persistent v
if isempty(v) || ~isvalid(v.figure) || elapsed < v.last
    v = open_view(flight);
end
AU = 149597870.7;
day = 86400;
v.last = elapsed;
p = state(1:3).' / AU;
addpoints(v.path, p(1), p(2), p(3));
set(v.craft, 'XData', p(1), 'YData', p(2), 'ZData', p(3));
for k = 1:numel(v.bodies)
    q = (bodies(:, v.bodies(k)) - bodies(:, 1)).' / AU;
    set(v.planet(k), 'XData', q(1), 'YData', q(2), 'ZData', q(3));
    set(v.label(k), 'Position', q);
    addpoints(v.orbit(k), q(1), q(2), q(3));
end
v.reach = max([v.reach, 1.1 * norm(p)]);
set(v.main, 'XLim', v.reach * [-1 1], 'YLim', v.reach * [-1 1], 'ZLim', v.reach * [-0.4 0.4]);
flown = [3 4 5 7];
limit = [5e5; 5e5; 1e5; 5e6];
inside = find(distance(:) < limit, 1);
if ~isempty(inside) && any(inside == 2) && distance(3) < limit(3)
    inside = 3;
end
if isempty(inside)
    v.near = 0;
    title(v.close, 'No flyby in progress', 'FontWeight', 'normal');
else
    b = flown(inside);
    centre = bodies(:, b) - bodies(:, 1);
    q = (state(1:3) - centre).' / flight.radius(b);
    if v.near ~= b
        v.near = b;
        clearpoints(v.trail);
        v.size = 1.2 * norm(q);
        set(v.close, 'XLim', v.size * [-1 1], 'YLim', v.size * [-1 1], 'ZLim', v.size * [-1 1]);
        set(v.globe, 'FaceColor', v.colours(b, :), 'Visible', 'on');
    end
    addpoints(v.trail, q(1), q(2), q(3));
    set(v.dot, 'XData', q(1), 'YData', q(2), 'ZData', q(3));
    title(v.close, sprintf('%s flyby, altitude %.0f km', v.names{b}, distance(inside) - flight.radius(b)), 'FontWeight', 'normal');
end
phases = {'Launch', 'Cruise', 'Approach', 'Flyby', 'Clean-up', 'Arrival'};
v.text.String = sprintf('Day %.1f of %.0f     %s     %.3f AU from the Sun     velocity change %.1f m/s     filter error %.2f km, three sigma %.2f km', ...
    elapsed / day, flight.stop_time / day, phases{phase + 1}, norm(p), 1e3 * total_dv, norm(estimate(1:3) - state(1:3)), 3 * sigma);
drawnow limitrate
end

function v = open_view(flight)
old = findall(groot, 'Type', 'figure', 'Tag', 'juice_live_view');
delete(old);
v.figure = figure('Name', 'JUICE live view', 'NumberTitle', 'off', 'Tag', 'juice_live_view', 'Color', 'w', 'Position', [80 80 1200 640]);
v.main = axes(v.figure, 'Position', [0.02 0.08 0.60 0.82], 'NextPlot', 'add', 'DataAspectRatio', [1 1 1]);
v.close = axes(v.figure, 'Position', [0.66 0.16 0.32 0.66], 'NextPlot', 'add', 'DataAspectRatio', [1 1 1]);
view(v.main, -20, 40);
view(v.close, -30, 30);
grid(v.main, 'on');
grid(v.close, 'on');
xlabel(v.main, 'AU');
xlabel(v.close, 'body radii');
v.names = {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter'};
v.colours = [240 180 40; 130 130 130; 214 150 60; 37 125 224; 150 150 150; 210 80 50; 190 130 90] / 255;
v.bodies = [2 3 4 6 7];
for k = 1:5
    c = v.colours(v.bodies(k), :);
    v.orbit(k) = animatedline(v.main, 'Color', c, 'LineStyle', ':', 'MaximumNumPoints', 3000);
    v.planet(k) = plot3(v.main, 0, 0, 0, 'o', 'MarkerFaceColor', c, 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
    v.label(k) = text(v.main, 0, 0, 0, ['  ' v.names{v.bodies(k)}], 'Color', [0.2 0.2 0.2]);
end
plot3(v.main, 0, 0, 0, 'o', 'MarkerFaceColor', v.colours(1, :), 'MarkerEdgeColor', 'none', 'MarkerSize', 12);
v.path = animatedline(v.main, 'Color', [0.1 0.1 0.1], 'LineWidth', 1.3, 'MaximumNumPoints', 1e5);
v.craft = plot3(v.main, 0, 0, 0, 'o', 'MarkerFaceColor', [0.85 0.1 0.4], 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
[x, y, z] = sphere(30);
v.globe = surf(v.close, x, y, z, 'EdgeColor', 'none', 'FaceColor', v.colours(4, :), 'Visible', 'off');
v.trail = animatedline(v.close, 'Color', [0.1 0.1 0.1], 'LineWidth', 1.3, 'MaximumNumPoints', 1e5);
v.dot = plot3(v.close, nan, nan, nan, 'o', 'MarkerFaceColor', [0.85 0.1 0.4], 'MarkerEdgeColor', 'none', 'MarkerSize', 7);
v.text = annotation(v.figure, 'textbox', [0.02 0.92 0.96 0.06], 'String', '', 'EdgeColor', 'none', 'FontSize', 11);
v.reach = 1.3;
v.near = 0;
v.size = 1;
v.last = -Inf;
end
