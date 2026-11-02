function c = json2matcell(arr)
% Convert a JSON array of 2D matrices (which jsondecode returns as a cell
% array of matrices, or collapses into a 3D numeric array when all matrices
% have equal size) into a cell array of 2D matrices.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(arr)
    c = cell(1, numel(arr));
    for ci = 1:numel(arr)
        m = arr{ci};
        if iscell(m) % array of row arrays (ragged rows)
            c{ci} = cell2mat(cellfun(@(r) r(:)', m(:), 'UniformOutput', false));
        else
            c{ci} = m;
        end
    end
elseif ndims(arr) == 3
    c = cell(1, size(arr, 1));
    for ci = 1:size(arr, 1)
        c{ci} = squeeze(arr(ci, :, :));
    end
elseif ismatrix(arr)
    c = {arr}; % single matrix
else
    c = {};
end
end
