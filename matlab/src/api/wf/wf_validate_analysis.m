function ok = wf_validate_analysis(analysis)
% OK = WF_VALIDATE_ANALYSIS(ANALYSIS)
%
% Validate an ANALYSIS struct from WF_ANALYZER: the optimized workflow must
% reference only nodes with a service law, and every detected sequence,
% parallel, loop and branch pattern must hold on the original link matrix.
%
% Twins: python line_solver.api.wf.WfAnalyzer.validate_analysis, JAR
% jline.api.wf.Wf_analyzer.validateAnalysis, C++ line/api/wf/wf_analyzer.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
if ~wf_validate_updated_workflow(analysis.optimizedWorkflow)
    return;
end
o = analysis.originalWorkflow;
p = analysis.detectedPatterns;
for k = 1:numel(p.sequences)
    if ~wf_validate_sequence(p.sequences{k}, o.linkMatrix)
        return;
    end
end
for k = 1:numel(p.parallels)
    if ~wf_validate_parallel_pattern(p.parallels{k}, o.linkMatrix, o.forkNodes, o.joinNodes)
        return;
    end
end
for k = 1:numel(p.loops)
    if ~wf_validate_loop_pattern(p.loops(k), o.linkMatrix, o.routerNodes)
        return;
    end
end
for k = 1:numel(p.branches)
    if ~wf_validate_branch_pattern(p.branches{k}, o.linkMatrix)
        return;
    end
end
ok = true;
end
