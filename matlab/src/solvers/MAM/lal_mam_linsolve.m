function [X, singular] = lal_mam_linsolve(A, B, side)
% [X, SINGULAR] = LAL_MAM_LINSOLVE(A, B, SIDE) solve A*X = B (SIDE 'left',
% default) or X*A = B (SIDE 'right'). SINGULAR is true when the LU
% factorization of A has an exactly zero pivot, the condition under which
% numpy.linalg.solve raises LinAlgError; X is then empty.
if nargin < 3, side = 'left'; end
A = full(A);
[~, U] = lu(A);
singular = isempty(A) || any(diag(U) == 0) || any(~isfinite(U(:)));
if singular
    X = [];
    return
end
w = warning('off', 'MATLAB:nearlySingularMatrix');
cleaner = onCleanup(@() warning(w));
if strcmp(side, 'right')
    X = full(B) / A;
else
    X = A \ full(B);
end
end
