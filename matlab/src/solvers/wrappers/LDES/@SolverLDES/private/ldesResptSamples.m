function [pooled, perRep] = ldesResptSamples(data, nstations, nclasses)
% [POOLED, PERREP] = LDESRESPTSAMPLES(DATA, NSTATIONS, NCLASSES)
%
% Normalize the engine's per-job response time blocks (CLI flag
% --respt-samples) into MATLAB cells.
%
% POOLED is an (nstations x nclasses) cell of column vectors read from the
% top-level "respTimeSamples" block, [station][class][sample]. Under
% replications it is the concatenation of the replications in order 0..R-1.
% Empty ({}) when the block is absent.
%
% PERREP is a 1 x R cell of (nstations x nclasses) cells read from the
% "respTimeSamplesRep" block, [rep][station][class][sample], each vector in
% departure order. The engine writes it only when R >= 2, so it is {} for a
% single run and for an engine that predates the block.
%
% jsondecode yields a cell array at any level whose children differ in size
% and an N-D numeric array when they happen to match (the dimensions then
% follow the nesting, outermost first). Both shapes are accepted at every
% level by peeling the leading dimension, so a numeric block cannot be sliced
% along the wrong axis.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

pooled = {};
perRep = {};
if ~isstruct(data)
    return
end
if isfield(data, 'respTimeSamples') && ~isempty(data.respTimeSamples)
    pooled = stationClassCell(data.respTimeSamples, nstations, nclasses);
end
if nargout > 1 && isfield(data, 'respTimeSamplesRep') && ~isempty(data.respTimeSamplesRep)
    reps = peel(data.respTimeSamplesRep);
    perRep = cell(1, numel(reps));
    for k = 1:numel(reps)
        perRep{k} = stationClassCell(reps{k}, nstations, nclasses);
    end
end
end

function out = stationClassCell(block, nstations, nclasses)
% OUT = STATIONCLASSCELL(BLOCK, NSTATIONS, NCLASSES)
% [station][class][sample] JSON value -> (nstations x nclasses) cell of columns.
out = cell(nstations, nclasses);
stations = peel(block);
for i = 1:min(numel(stations), nstations)
    classes = peel(stations{i});
    for r = 1:min(numel(classes), nclasses)
        v = classes{r};
        if iscell(v)
            v = cell2mat(v(:));
        end
        if ~isempty(v)
            out{i, r} = double(v(:));
        end
    end
end
end

function c = peel(x)
% C = PEEL(X)
% Children of one JSON array level: the elements of a cell, or the slices of a
% numeric array along its leading dimension with that dimension dropped.
if iscell(x)
    c = x(:)';
    return
end
if isempty(x)
    c = {};
    return
end
sz = size(x);
rest = sz(2:end);
if numel(rest) == 1
    rest = [rest 1];
end
c = cell(1, sz(1));
for k = 1:sz(1)
    c{k} = reshape(x(k, :), rest);
end
end
