function marks = json2markcellseq(raw)
% MARKS = JSON2MARKCELLSEQ(RAW)
% The MARK-MAJOR nesting of a marked schedule: an array over MARKS of an array
% over SEGMENTS. Each mark's inner array goes through json2matcellseq, so the
% collapsed layouts jsondecode produces for equally-shaped segments are handled
% there once rather than twice. Returns a 1-by-K cell of 1-by-n cells.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(raw)
    marks = cell(1, numel(raw));
    for c = 1:numel(raw)
        marks{c} = linemodel.json2matcellseq(raw{c});
    end
elseif isnumeric(raw) && ndims(raw) == 4
    % (K x n x h x h): marks outermost, then segments
    marks = cell(1, size(raw,1));
    for c = 1:size(raw,1)
        marks{c} = linemodel.json2matcellseq(squeeze(raw(c,:,:,:)));
    end
elseif isnumeric(raw) && ndims(raw) == 3
    % (K x n x h): one-row segments, e.g. the exit vectors of an MPHt
    marks = cell(1, size(raw,1));
    for c = 1:size(raw,1)
        marks{c} = linemodel.json2matcellseq(squeeze(raw(c,:,:)));
    end
elseif isnumeric(raw) && ismatrix(raw)
    % (K x n) of SCALARS: jsondecode collapses a 1-by-1 segment matrix to a bare
    % number, so a one-phase marked schedule arrives fully flattened. The outer
    % dimension is always the mark count, so row c holds mark c's n segments and
    % each entry is a 1-by-1 matrix. json2matcellseq cannot be reused here: given
    % a row it would read the whole row as ONE segment.
    marks = cell(1, size(raw,1));
    for c = 1:size(raw,1)
        segs = cell(1, size(raw,2));
        for k = 1:size(raw,2)
            segs{k} = raw(c,k);
        end
        marks{c} = segs;
    end
else
    line_error('LINE:input:Format', 'linemodel_load', 'json2markcellseq: unrecognised marked segment array layout');
end
end
