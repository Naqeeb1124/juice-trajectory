function c = body_constants()
persistent cached
if ~isempty(cached)
    c = cached;
    return
end
ids = struct('Sun', '10', 'Mercury', '199', 'Venus', '299', 'Earth', '399', 'Moon', '301', ...
    'Mars', '4', 'Jupiter', '5', 'Saturn', '6', 'Uranus', '7', 'Neptune', '8');
radius_ids = struct('Sun', '10', 'Mercury', '199', 'Venus', '299', 'Earth', '399', 'Moon', '301', ...
    'Mars', '499', 'Jupiter', '599', 'Saturn', '699', 'Uranus', '799', 'Neptune', '899');
names = fieldnames(ids);
for k = 1:numel(names)
    n = names{k};
    c.mu.(n) = cspice_bodvrd(ids.(n), 'GM', 1);
    radii = cspice_bodvrd(radius_ids.(n), 'RADII', 3);
    c.radius.(n) = radii(1);
    c.id.(n) = ids.(n);
end
c.au = 149597870.7;
c.day = 86400;
c.speed_of_light = 299792.458;
cached = c;
end
