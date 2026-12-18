function s = wf_quick_analysis(source)
% S = WF_QUICK_ANALYSIS(SOURCE)
%
% Quick workflow inspection: the SUMMARY export of WORKFLOW_MANAGER.
%
% Twins: python quick_analysis, JAR WorkflowManager.quickAnalysis.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
s = workflow_manager(source, 'export', 'SUMMARY');
end
