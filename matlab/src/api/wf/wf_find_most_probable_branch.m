function [node, prob] = wf_find_most_probable_branch(pattern)
% [NODE, PROB] = WF_FIND_MOST_PROBABLE_BRANCH(PATTERN)
%
% Branch node of PATTERN with the largest probability (the first on ties), and
% that probability; both [] when the pattern has no branch.
%
% Twins: python line_solver.api.wf.find_most_probable_branch, JAR
% jline.api.wf.Wf_branch_detector.findMostProbableBranch, C++
% line/api/wf/wf_branch_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

node = [];
prob = [];
if isempty(pattern.branchNodes)
    return;
end
[prob, idx] = max(pattern.probabilities);
node = pattern.branchNodes(idx);
end
