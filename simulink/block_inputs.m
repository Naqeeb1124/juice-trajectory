function block_inputs(p, names)
for k = 1:numel(names)
    add_block('simulink/Sources/In1', [p '/' names{k}], 'Position', [30 60 * k 60 60 * k + 14]);
end
end
