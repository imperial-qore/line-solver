function ok = wf_validate_updated_workflow(workflow)
% OK = WF_VALIDATE_UPDATED_WORKFLOW(WORKFLOW)
%
% True when every node referenced by the link matrix of WORKFLOW (a struct from
% WF_UPDATE_PATTERNS) has a service law in its serviceParameters map.
%
% Twins: python line_solver.api.wf.validate_updated_workflow, JAR
% jline.api.wf.Wf_pattern_updater.validateUpdatedWorkflow, C++
% line/api/wf/wf_pattern_updater.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = true;
L = workflow.linkMatrix;
if isempty(L)
    return;
end
for node = unique([L(:,1); L(:,2)])'
    if ~isKey(workflow.serviceParameters, node)
        ok = false;
        return;
    end
end
end
