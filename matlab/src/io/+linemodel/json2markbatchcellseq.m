function blocks = json2markbatchcellseq(raw)
% BLOCKS = JSON2MARKBATCHCELLSEQ(RAW)
% The MARK-MAJOR, then BATCH, then SEGMENT nesting of a batch marked schedule.
% Only the OUTER mark level is peeled here: what remains under one mark is an
% array over BATCH SIZES of an array over SEGMENTS, which is structurally the
% same shape json2markcellseq already reads, so the four collapsed layouts
% jsondecode can produce are handled there once rather than twice.
% Returns a 1-by-K cell of 1-by-B cells of 1-by-n cells.
%
% reshape, never squeeze, to peel the mark: with one batch size or one segment
% squeeze would drop that axis too and the blocks would come back a level short.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(raw)
    blocks = cell(1, numel(raw));
    for c = 1:numel(raw)
        blocks{c} = linemodel.json2markcellseq(raw{c});
    end
elseif isnumeric(raw) && ndims(raw) == 5
    % (K x B x n x h x h)
    blocks = cell(1, size(raw,1));
    for c = 1:size(raw,1)
        blocks{c} = linemodel.json2markcellseq(reshape(raw(c,:,:,:,:), size(raw,2), size(raw,3), size(raw,4), size(raw,5)));
    end
elseif isnumeric(raw) && ndims(raw) == 4
    % (K x B x n x h): one-row segments
    blocks = cell(1, size(raw,1));
    for c = 1:size(raw,1)
        blocks{c} = linemodel.json2markcellseq(reshape(raw(c,:,:,:), size(raw,2), size(raw,3), size(raw,4)));
    end
elseif isnumeric(raw) && ndims(raw) == 3
    % (K x B x n) of SCALARS: a one-phase schedule arrives fully flattened.
    blocks = cell(1, size(raw,1));
    for c = 1:size(raw,1)
        blocks{c} = linemodel.json2markcellseq(reshape(raw(c,:,:), size(raw,2), size(raw,3)));
    end
else
    line_error('LINE:input:Format', 'linemodel_load', 'json2markbatchcellseq: unrecognised batch marked segment array layout');
end
end
