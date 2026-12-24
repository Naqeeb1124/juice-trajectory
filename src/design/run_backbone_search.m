function run_backbone_search()
root = setup_project();
load_kernels();
start_pool();
names = {'EVEEJ', 'EVEJ', 'EVVEJ', 'EMEEJ', 'EMEJ', 'EEJ', 'EVMEJ', 'EVEMEJ', 'EVEVEJ', 'EVVEEJ', 'EVEEEJ'};
code = struct('E', 4, 'V', 3, 'M', 6, 'J', 7);
S = struct();
for k = 1:numel(names)
    sequence = arrayfun(@(ch) code.(ch), names{k});
    o = default_search_options(sequence);
    if numel(sequence) >= 6
        o.first_epochs = o.first_epochs(1:2:end);
        o.tolerance = 0.05;
    end
    tic;
    L = search_backbones(sequence, o);
    S.(names{k}) = struct('sequence', sequence, 'list', L, 'options', o);
    if isempty(L)
        fprintf('%-7s 0 candidates %.0f s\n', names{k}, toc);
    else
        nb = numel(sequence);
        fprintf('%-7s %d candidates, lowest first V-infinity %.3f, %.0f s\n', names{k}, size(L, 1), min(L(:, 3 * nb - 1)), toc);
    end
    save(fullfile(root, 'build', 'backbones.mat'), '-struct', 'S');
end
end
