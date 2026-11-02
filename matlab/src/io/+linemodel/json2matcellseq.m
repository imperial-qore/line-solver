function segs = json2matcellseq(raw)
% SEGS = JSON2MATCELLSEQ(RAW)
% A JSON array of matrices decodes either as a cell of rows or, when every
% segment has the same shape, as one numeric array with the segment on the first
% dimension. Normalise both to a 1-by-n cell of matrices.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(raw)
    segs = cell(1, numel(raw));
    for k = 1:numel(raw)
        segs{k} = linemodel.json2mat(raw{k});
    end
elseif isnumeric(raw) && ndims(raw) == 3
    segs = cell(1, size(raw,1));
    for k = 1:size(raw,1)
        segs{k} = squeeze(raw(k,:,:));
    end
elseif isnumeric(raw)
    segs = cell(1, size(raw,1));
    for k = 1:size(raw,1)
        segs{k} = raw(k,:);
    end
else
    line_error('LINE:input:Format', 'linemodel_load', 'json2matcellseq: unrecognised segment array layout');
end
end
