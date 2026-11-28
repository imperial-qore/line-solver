function idx = lal_cartesian(sizes)
% IDX = LAL_CARTESIAN(SIZES) all index tuples, last position fastest
%
% Row order matches Python itertools.product. Any zero size gives no rows.
p = numel(sizes);
total = prod(sizes);
idx = zeros(total, p);
if total == 0, return; end
for j = 1:p
    inner = prod(sizes(j+1:end));
    outer = total / (inner * sizes(j));
    col = kron((1:sizes(j))', ones(inner, 1));
    idx(:, j) = repmat(col, outer, 1);
end
end
