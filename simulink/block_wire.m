function block_wire(p, pairs)
for k = 1:size(pairs, 1)
    add_line(p, pairs{k, 1}, pairs{k, 2}, 'autorouting', 'on');
end
end
