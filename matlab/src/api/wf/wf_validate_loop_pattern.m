function ok = wf_validate_loop_pattern(loopNode, linkMatrix, routerNodes)
% OK = WF_VALIDATE_LOOP_PATTERN(LOOPNODE, LINKMATRIX, ROUTERNODES)
%
% True when LOOPNODE feeds a router that feeds it back.
%
% Twins: python line_solver.api.wf.validate_loop_pattern, JAR
% jline.api.wf.Wf_loop_detector.validateLoopPattern, C++
% line/api/wf/wf_loop_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
if isempty(linkMatrix)
    return;
end
for r = linkMatrix(linkMatrix(:,1) == loopNode, 2)'
    if any(routerNodes == r) && any(linkMatrix(:,1) == r & linkMatrix(:,2) == loopNode)
        ok = true;
        return;
    end
end
end
