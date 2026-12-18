function ok = wf_validate_branch_pattern(pattern, linkMatrix)
% OK = WF_VALIDATE_BRANCH_PATTERN(PATTERN, LINKMATRIX)
%
% True when the probabilities of PATTERN (a struct from WF_DETECT_BRANCHES) sum
% to 1 within 0.01, it has a fork node, and every branch node is a successor of
% that fork node in LINKMATRIX.
%
% Twins: python line_solver.api.wf.validate_branch_pattern, JAR
% jline.api.wf.Wf_branch_detector.validateBranchPattern, C++
% line/api/wf/wf_branch_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
if abs(sum(pattern.probabilities) - 1.0) > 0.01
    return;
end
if isempty(pattern.forkNode) || isempty(linkMatrix)
    return;
end
forkTargets = linkMatrix(linkMatrix(:,1) == pattern.forkNode, 2);
if isempty(forkTargets)
    return;
end
ok = all(ismember(pattern.branchNodes, forkTargets));
end
