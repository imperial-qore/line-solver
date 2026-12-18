function stats = wf_get_branch_stats(patterns)
% STATS = WF_GET_BRANCH_STATS(PATTERNS)
%
% Statistics of the detected branch patterns (a cell array of structs from
% WF_DETECT_BRANCHES): numPatterns, totalBranchNodes, avgBranches, maxBranches,
% minBranches, avgEntropy and avgBalance.
%
% Twins: python line_solver.api.wf.get_branch_stats, JAR
% jline.api.wf.Wf_branch_detector.getBranchStats, C++
% line/api/wf/wf_branch_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

counts = zeros(1, numel(patterns));
ent = zeros(1, numel(patterns));
bal = zeros(1, numel(patterns));
for k = 1:numel(patterns)
    counts(k) = numel(patterns{k}.branchNodes);
    d = wf_calculate_branch_diversity(patterns{k});
    ent(k) = d.entropy;
    bal(k) = d.balance;
end
stats = struct();
stats.numPatterns = numel(patterns);
stats.totalBranchNodes = sum(counts);
if isempty(counts)
    stats.avgBranches = 0.0;
    stats.maxBranches = 0;
    stats.minBranches = 0;
    stats.avgEntropy = 0.0;
    stats.avgBalance = 0.0;
else
    stats.avgBranches = mean(counts);
    stats.maxBranches = max(counts);
    stats.minBranches = min(counts);
    stats.avgEntropy = mean(ent);
    stats.avgBalance = mean(bal);
end
end
