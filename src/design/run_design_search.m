function run_design_search(starts, output, joi_weight, names)
root = setup_project();
load_kernels();
c = design_constraints();
c.joi_weight = joi_weight;
S = load(fullfile(root, 'build', 'backbones.mat'));
if nargin < 4
    names = fieldnames(S);
end
tasks = {};
for k = 1:numel(names)
    q = S.(names{k});
    rows = cluster_backbones(q, cspice_str2et('2023-10-01T00:00:00'), 40, 12);
    fprintf('%s %d clusters\n', names{k}, size(rows, 1));
    for r = 1:size(rows, 1)
        for lega = [false true]
            for night = [false true]
                none = zeros(1, numel(q.sequence) - 1);
                tasks{end + 1} = {rows(r, :), q.sequence, [0; 0], [0; 0], 1, lega, none, night};
                tasks{end + 1} = {rows(r, :), q.sequence, [0; 1], [0; 1], 1, lega, none, night};
                tasks{end + 1} = {rows(r, :), q.sequence, [0; 1], [0; 2], 1, lega, none, night};
                tasks{end + 1} = {rows(r, :), q.sequence, [0; 0; 0], [0; 0; 0], 2, lega, none, night};
            end
        end
    end
end
fprintf('%d tasks\n', numel(tasks));
start_pool();
parfevalOnAll(@load_kernels, 0);
results = cell(1, numel(tasks));
tic;
parfor k = 1:numel(tasks)
    rng(1000 + k);
    a = tasks{k};
    p = make_problem(a{:}, c);
    results{k} = multistart_design(p, starts);
end
optima = [results{:}];
[~, order] = sort(cellfun(@(s) s.objective, optima));
optima = optima(order);
save(fullfile(root, 'build', output), 'optima');
fprintf('%d local optima in %.0f s\n', numel(optima), toc);
for k = 1:min(60, numel(optima))
    describe_design(optima{k});
end
end
