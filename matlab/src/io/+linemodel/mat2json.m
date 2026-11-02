function c = mat2json(M)
% C = MAT2JSON(M)
% Cell of row cells, so jsonencode writes a 2-D ARRAY at every size. A bare
% numeric matrix collapses to a scalar at 1x1 and to a flat array at 1xn, and
% the readers on the other side of the interchange (line-cli, the Python
% loader) require nested arrays: a one-phase APH written as "T": -1 aborts the
% C++ reader with 'type must be array, but is number'.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
M = double(full(M));
c = cell(1, size(M, 1));
for rr = 1:size(M, 1)
    c{rr} = num2cell(M(rr, :));
end
end
