function [r, v] = body_state(name, et, center)
if nargin < 3
    center = '10';
end
c = body_constants();
if isfield(c.id, name)
    target = c.id.(name);
else
    target = name;
end
s = cspice_spkezr(target, et(:).', 'ECLIPJ2000', 'NONE', center);
r = s(1:3, :);
v = s(4:6, :);
end
