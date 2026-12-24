function start_pool()
if ~isempty(gcp('nocreate'))
    return
end
workers = min(8, feature('numcores'));
if ispc
    [~, m] = memory();
    workers = max(2, min(workers, floor(m.SystemMemory.Available / 2.4e9)));
end
parpool('Processes', workers);
end
