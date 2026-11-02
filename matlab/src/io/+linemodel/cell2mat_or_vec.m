function v = cell2mat_or_vec(x)
% jsondecode yields a numeric column for a homogeneous array but a cell when the
% writer emitted num2cell; normalize both to a row vector.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(x)
    v = cell2mat(x(:)');
else
    v = double(x(:)');
end
end
