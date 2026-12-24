function export_reference()
root = setup_project();
load_kernels();
names = {'fixed', 'free'};
for k = 1:2
    S = load(fullfile(root, 'build', ['finite_' names{k} '.mat']));
    sol = S.sol;
    options = S.q.settings.options;
    wet_mass = S.q.settings.wet_mass;
    information = rmfield(S.info, intersect(fieldnames(S.info), {'reduced_curvature'}));
    save(fullfile(root, 'results', ['reference_' names{k} '.mat']), 'sol', 'options', 'wet_mass', 'information');
end
end
