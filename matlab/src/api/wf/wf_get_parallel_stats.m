function stats = wf_get_parallel_stats(patterns)
% STATS = WF_GET_PARALLEL_STATS(PATTERNS)
%
% Statistics of the detected parallel patterns (a cell array of node vectors):
% fields numPatterns, totalParallelNodes, avgParallelism and maxParallelism.
%
% Twins: python line_solver.api.wf.get_parallel_stats, JAR
% jline.api.wf.Wf_parallel_detector.getParallelStats, C++
% line/api/wf/wf_parallel_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lens = cellfun(@numel, patterns(:)');
stats = struct();
stats.numPatterns = numel(patterns);
stats.totalParallelNodes = sum(lens);
if isempty(lens)
    stats.avgParallelism = 0.0;
    stats.maxParallelism = 0;
else
    stats.avgParallelism = mean(lens);
    stats.maxParallelism = max(lens);
end
end
