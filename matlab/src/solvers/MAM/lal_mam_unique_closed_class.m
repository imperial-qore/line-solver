function tf = lal_mam_unique_closed_class(A)
% TF = LAL_MAM_UNIQUE_CLOSED_CLASS(A) whether the directed graph with
% adjacency A (square, nonzero = edge) has exactly one closed communicating
% class. MATLAB port of solver_mam.lal_qbd.unique_closed_class.
n = size(A, 1);
A = sparse(double(A ~= 0));
comp = conncomp(digraph(A), 'Type', 'strong');
count = max([comp, 0]);
if count == 1
    tf = true;
    return
end
[ii, jj] = find(A);
cross = comp(ii) ~= comp(jj);
opened = false(1, count);
opened(comp(ii(cross))) = true;
tf = n > 0 && nnz(~opened) == 1;
end
