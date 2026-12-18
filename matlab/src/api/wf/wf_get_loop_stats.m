function stats = wf_get_loop_stats(loopNodes, linkMatrix, routerNodes)
% STATS = WF_GET_LOOP_STATS(LOOPNODES, LINKMATRIX, ROUTERNODES)
%
% Statistics of the detected loops: numLoops, avgLoopProbability,
% maxLoopProbability, minLoopProbability, avgExpectedIterations and
% maxExpectedIterations (the last two over the finite expectations only).
%
% Twins: python line_solver.api.wf.get_loop_stats, JAR
% jline.api.wf.Wf_loop_detector.getLoopStats, C++ line/api/wf/wf_loop_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

stats = struct();
stats.numLoops = numel(loopNodes);
probs = zeros(1, numel(loopNodes));
for k = 1:numel(loopNodes)
    probs(k) = wf_get_loop_probability(loopNodes(k), linkMatrix, routerNodes);
end
if isempty(probs)
    stats.avgLoopProbability = 0.0;
    stats.maxLoopProbability = 0.0;
    stats.minLoopProbability = 0.0;
else
    stats.avgLoopProbability = mean(probs);
    stats.maxLoopProbability = max(probs);
    stats.minLoopProbability = min(probs);
end
its = [];
for k = 1:numel(probs)
    v = wf_get_expected_loop_iterations(probs(k));
    if isfinite(v)
        its(end+1) = v; %#ok<AGROW>
    end
end
if isempty(its)
    stats.avgExpectedIterations = 0.0;
    stats.maxExpectedIterations = 0.0;
else
    stats.avgExpectedIterations = mean(its);
    stats.maxExpectedIterations = max(its);
end
end
