function block_outputs(p, names)
for k = 1:numel(names)
    add_block('simulink/Sinks/Out1', [p '/' names{k}], 'Position', [1000 60 * k 1030 60 * k + 14]);
end
end
