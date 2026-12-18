function chains = wf_detect_sequences(linkMatrix, serviceNodes)
% CHAINS = WF_DETECT_SEQUENCES(LINKMATRIX, SERVICENODES)
%
% Detect sequence patterns in a workflow. LINKMATRIX is an m x 3 matrix with
% one row [start, end, probability] per link (node ids are MATLAB 1-based node
% indices here, and 0-based in the JAR, Python and C++ twins); SERVICENODES
% lists the service node ids. CHAINS is a cell array, one row vector of
% connected service nodes per detected chain.
%
% A chain is built from the links that join two service nodes, extending the
% first remaining link forwards and backwards; as many chains as half the
% number of service nodes appearing in exactly one such link are extracted.
%
% Twins: python line_solver.api.wf.detect_sequences, JAR
% jline.api.wf.Wf_sequence_detector.detectSequences, C++
% line/api/wf/wf_sequence_detector.h. Based on AUTO_Sequence_Detector.m of the
% MDN toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

chains = {};
conns = zeros(0,2);
if ~isempty(linkMatrix)
    keep = ismember(linkMatrix(:,1), serviceNodes) & ismember(linkMatrix(:,2), serviceNodes);
    conns = linkMatrix(keep, 1:2);
end
if isempty(conns)
    return;
end
ids = conns(:);
u = unique(ids);
counts = zeros(size(u));
for k = 1:numel(u)
    counts(k) = sum(ids == u(k));
end
numSequences = floor(sum(counts == 1) / 2);
for s = 1:numSequences
    if isempty(conns)
        break;
    end
    [seq, conns] = build_sequence_chain(conns);
    if ~isempty(seq)
        chains{end+1} = seq; %#ok<AGROW>
    end
end
end

function [seq, conns] = build_sequence_chain(conns)
% Build one chain from the first link, extending it forward and backward, and
% drop the links it used.
first = conns(1,1);
last = conns(1,2);
seq = [first, last];
used = 1;
found = true;
while found
    found = false;
    currentSize = numel(seq);
    for i = 2:size(conns,1)
        if any(used == i)
            continue;
        end
        s = conns(i,1);
        e = conns(i,2);
        if s == last
            last = e;
            seq(end+1) = e; %#ok<AGROW>
            used(end+1) = i; %#ok<AGROW>
            found = true;
        elseif e == first
            first = s;
            seq = [s, seq]; %#ok<AGROW>
            used(end+1) = i; %#ok<AGROW>
            found = true;
        end
    end
    found = found && numel(seq) > currentSize;
end
conns(used,:) = [];
end
