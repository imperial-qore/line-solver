function insights = wf_get_optimization_insights(source)
% INSIGHTS = WF_GET_OPTIMIZATION_INSIGHTS(SOURCE)
%
% Workflow optimization insights for solver tuning: the recommendations of
% WF_GET_OPTIMIZATION_RECOMMENDATIONS, one note per detected pattern kind and
% the performance predictions the reduction ratio supports. SOURCE is anything
% WF_ANALYZER accepts, or its result.
%
% Twins: python WfAutoIntegration.get_optimization_insights, JAR
% Wf_auto_integration.getOptimizationInsights.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isstruct(source) && isfield(source, 'detectedPatterns')
    analysis = source;
else
    analysis = wf_analyzer(source);
end
p = analysis.detectedPatterns;
insights = struct();
insights.recommendations = wf_get_optimization_recommendations(analysis);

pat = struct();
if ~isempty(p.sequences)
    pat.sequenceOptimization = 'Consider merging sequential services to reduce overhead';
end
if ~isempty(p.parallels)
    pat.parallelOptimization = 'Parallel patterns can benefit from resource pooling strategies';
end
if ~isempty(p.loops)
    pat.loopOptimization = 'High-probability loops may benefit from caching or memoization';
end
if ~isempty(p.branches)
    avgBranches = mean(cellfun(@(b) numel(b.branchNodes), p.branches));
    if avgBranches > 3
        pat.branchOptimization = 'Complex branching patterns - consider load balancing strategies';
    end
end
insights.patternInsights = pat;

pred = struct();
rr = analysis.statistics.updateStats.reductionRatio;
if rr > 0.1
    pred.complexityReduction = sprintf('Expected %d%% reduction in solve time', fix(rr * 100));
end
if ~isempty(p.parallels)
    pred.parallelizationPotential = 'High potential for parallel execution optimization';
end
if ~isempty(p.loops)
    pred.convergenceConsiderations = 'Loop patterns may affect solver convergence rates';
end
insights.performancePredictions = pred;
end
