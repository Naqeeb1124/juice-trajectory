function start_pool()
if isempty(gcp('nocreate'))
    parpool('Processes', min(8, feature('numcores')));
end
end
