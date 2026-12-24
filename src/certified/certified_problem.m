function p = certified_problem()
day = 86400;
t = @(s) cspice_str2et(s);
p.bodies = [4 3 4 4 7];
p.start = [t('2024-07-06T00:00:00') t('2025-07-18T00:00:00') t('2026-08-15T00:00:00') t('2028-12-16T00:00:00') t('2031-01-03T00:00:00')];
p.span_days = [96 96 96 72 448];
p.legs = {[0 0; 1 1; 1 2], [0 0; 1 1; 1 2], [0 0; 1 1; 1 2; 2 1; 2 2], [0 0]};
p.periapsis = [0 6051.8 6378.1366 6378.1366 0] + 300;
p.mu = [0 324858.592 398600.435507 398600.435507 126712764.1];
p.jupiter_periapsis = 14 * 71492;
p.first_step = 2;
p.scale = [1 1 1 1 16];
p.leverage = 0.5;
p.slice_width = 0.02;
p.slice_from = 1 / 64;
p.day = day;
end
