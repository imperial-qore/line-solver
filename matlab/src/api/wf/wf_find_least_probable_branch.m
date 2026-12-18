function [node, prob] = wf_find_least_probable_branch(pattern)
% [NODE, PROB] = WF_FIND_LEAST_PROBABLE_BRANCH(PATTERN)
%
% Branch node of PATTERN with the smallest probability (the first on ties), and
% that probability; both [] when the pattern has no branch.
%
% Twins: python line_solver.api.wf.find_least_probable_branch, JAR
% jline.api.wf.Wf_branch_detector.findLeastProbableBranch, C++
% line/api/wf/wf_branch_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

node = [];
prob = [];
if isempty(pattern.branchNodes)
    return;
end
[prob, idx] = min(pattern.probabilities);
node = pattern.branchNodes(idx);
end
