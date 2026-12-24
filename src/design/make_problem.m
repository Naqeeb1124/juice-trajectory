function p = make_problem(backbone, sequence, first_leg_revs, first_leg_branch, first_dsms, lega, other_dsms, night, c)
nb = numel(sequence) + 1;
nl = nb - 1;
p = c;
p.sequence = [4 sequence];
p.t_ref = c.launch_window(1);
p.dsm_count = [first_dsms other_dsms];
p.revs = zeros(4, nl);
p.branch = zeros(4, nl);
p.revs(1:first_dsms + 1, 1) = first_leg_revs;
p.branch(1:first_dsms + 1, 1) = first_leg_branch;
n = numel(sequence);
for k = 2:nl
    N = backbone(n + k - 1);
    b = backbone(2 * n - 1 + k - 1);
    p.revs(p.dsm_count(k) + 1, k) = N;
    p.branch(p.dsm_count(k) + 1, k) = b;
end
p.lega = lega;
p.night = night;
p.launch_vinf_max = c.launch_vinf_day;
if night
    p.launch_vinf_max = c.launch_vinf_night;
end
p.min_altitude = p.flyby_altitude_min * ones(1, nb);
p.backbone_epochs = backbone(1:n);
end
