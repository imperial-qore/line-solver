function p = wf_get_loop_probability(serviceNode, linkMatrix, routerNodes)
% P = WF_GET_LOOP_PROBABILITY(SERVICENODE, LINKMATRIX, ROUTERNODES)
%
% Loop probability of a service node: the probability on the link that takes a
% router fed by SERVICENODE back to SERVICENODE, or 0 when there is none.
%
% Twins: python line_solver.api.wf.get_loop_probability, JAR
% jline.api.wf.Wf_loop_detector.getLoopProbability, C++
% line/api/wf/wf_loop_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

p = 0.0;
if isempty(linkMatrix)
    return;
end
for i = 1:size(linkMatrix,1)
    if linkMatrix(i,1) == serviceNode && any(routerNodes == linkMatrix(i,2))
        r = linkMatrix(i,2);
        for j = 1:size(linkMatrix,1)
            if linkMatrix(j,1) == r && linkMatrix(j,2) == serviceNode
                p = linkMatrix(j,3);
                return;
            end
        end
    end
end
end
