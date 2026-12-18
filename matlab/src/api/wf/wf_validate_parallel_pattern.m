function ok = wf_validate_parallel_pattern(pattern, linkMatrix, forkNodes, joinNodes)
% OK = WF_VALIDATE_PARALLEL_PATTERN(PATTERN, LINKMATRIX, FORKNODES, JOINNODES)
%
% True when PATTERN has at least two nodes, all of which are fed by exactly one
% common fork and drain into exactly one common join.
%
% Twins: python line_solver.api.wf.validate_parallel_pattern, JAR
% jline.api.wf.Wf_parallel_detector.validateParallelPattern, C++
% line/api/wf/wf_parallel_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
if numel(pattern) < 2 || isempty(linkMatrix)
    return;
end
sources = [];
targets = [];
for node = pattern(:)'
    sources = [sources; linkMatrix(linkMatrix(:,2) == node & ismember(linkMatrix(:,1), forkNodes), 1)]; %#ok<AGROW>
    targets = [targets; linkMatrix(linkMatrix(:,1) == node & ismember(linkMatrix(:,2), joinNodes), 2)]; %#ok<AGROW>
end
ok = numel(unique(sources)) == 1 && numel(unique(targets)) == 1;
end
