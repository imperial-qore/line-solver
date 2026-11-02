function m = json2mat(arr)
% Convert a JSON 2D array to a numeric matrix. jsondecode returns a numeric
% matrix for a rectangular array of numbers, but a cell array of row vectors
% when the rows differ in length or when the array was written through a cell
% wrapper.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(arr)
    m = cell2mat(cellfun(@(r) double(r(:)'), arr(:), 'UniformOutput', false));
else
    m = double(arr);
end
end
