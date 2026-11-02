function tbl = firingdep_scaling_table(g, slotIdx, caps, nnodes, nclasses)
% Materialize the firing-rate dependence handle g(M) over the box lattice of the
% enabling (place,class) slots, 0 <= count(s) <= caps(s). M is the full
% node-indexed marking matrix (nnodes x nclasses); only the enabling slots vary,
% all other entries are held at 0. Keyed by the comma-joined 0-based slot counts,
% matching the JAR/Python readers. g returns a positive scalar multiplier.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
tbl = configureDictionary('string','cell');
P = size(slotIdx, 1);
shp = caps + 1;
total = prod(shp);
for i = 1:total
    li = i - 1; c = zeros(1, P);
    for d = 1:P, c(d) = mod(li, shp(d)); li = floor(li / shp(d)); end
    M = zeros(nnodes, nclasses);
    for d = 1:P, M(slotIdx(d,1), slotIdx(d,2)) = c(d); end
    v = double(g(M));
    if ~isscalar(v), v = v(1); end
    if ~isfinite(v), v = 0; end
    key = strjoin(arrayfun(@(x) sprintf('%d', x), c, 'UniformOutput', false), ',');
    tbl{key} = v;
end
end
