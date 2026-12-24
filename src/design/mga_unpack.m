function q = mga_unpack(z, p)
nb = numel(p.sequence);
nl = nb - 1;
q.epochs = p.t_ref + z(1:nb).' * 86400;
i = nb;
q.fraction = zeros(3, nl);
q.position = zeros(3, 3, nl);
for k = 1:nl
    m = p.dsm_count(k);
    q.fraction(1:m, k) = z(i + (1:m));
    i = i + m;
    q.position(:, 1:m, k) = reshape(z(i + (1:3 * m)), 3, m);
    i = i + 3 * m;
end
q.lega = [];
if p.lega
    q.lega = z(i + (1:3));
end
end
