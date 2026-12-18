function stats = wf_get_update_stats(originalMatrix, updatedWorkflow)
% STATS = WF_GET_UPDATE_STATS(ORIGINALMATRIX, UPDATEDWORKFLOW)
%
% Statistics of a pattern update: originalLinks, updatedLinks, linksReduced,
% serviceNodes (laws left) and reductionRatio (links removed over original).
%
% Twins: python line_solver.api.wf.get_update_stats, JAR
% jline.api.wf.Wf_pattern_updater.getUpdateStats, C++
% line/api/wf/wf_pattern_updater.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isempty(originalMatrix)
    originalRows = 0;
else
    originalRows = size(originalMatrix, 1);
end
if isempty(updatedWorkflow.linkMatrix)
    updatedRows = 0;
else
    updatedRows = size(updatedWorkflow.linkMatrix, 1);
end
stats = struct();
stats.originalLinks = originalRows;
stats.updatedLinks = updatedRows;
stats.linksReduced = originalRows - updatedRows;
stats.serviceNodes = updatedWorkflow.serviceParameters.Count;
if originalRows > 0
    stats.reductionRatio = (originalRows - updatedRows) / originalRows;
else
    stats.reductionRatio = 0.0;
end
end
