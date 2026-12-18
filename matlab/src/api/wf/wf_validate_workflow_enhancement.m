function ok = wf_validate_workflow_enhancement(source, options)
% OK = WF_VALIDATE_WORKFLOW_ENHANCEMENT(SOURCE, OPTIONS)
%
% True when the workflow-aware recommendation is sensible: confidence above 0.1,
% a non-empty reasoning and a valid analysis (WF_VALIDATE_ANALYSIS).
%
% Twins: python WfAutoIntegration.validate_workflow_enhancement, JAR
% Wf_auto_integration.validateWorkflowEnhancement.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2
    options = [];
end
rec = wf_auto_integration(source, options);
analysis = wf_analyzer(source);
ok = rec.confidence > 0.1 && ~isempty(rec.reasoning) && wf_validate_analysis(analysis);
end
