function [bodies, rates] = all_bodies(t)
bodies = zeros(3, 10);
rates = zeros(3, 10);
for b = 1:10
    [bodies(:, b), rates(:, b)] = ephemeris(t, b);
end
end
