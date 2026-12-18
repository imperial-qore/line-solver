function recs = wf_get_optimization_recommendations(analysis)
% RECS = WF_GET_OPTIMIZATION_RECOMMENDATIONS(ANALYSIS)
%
% Optimization recommendations (a cell array of text lines) for an ANALYSIS
% struct from WF_ANALYZER: one line per kind of detected pattern, one for
% branches with entropy above 1 (load balancing), and one when the pattern
% update reduced the number of links by more than 10%.
%
% Twins: python line_solver.api.wf.WfAnalyzer.get_optimization_recommendations,
% JAR jline.api.wf.Wf_analyzer.getOptimizationRecommendations, C++
% line/api/wf/wf_analyzer.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

recs = {};
p = analysis.detectedPatterns;
if ~isempty(p.sequences)
    recs{end+1} = sprintf('Found %d sequence patterns that can be simplified', numel(p.sequences));
end
if ~isempty(p.parallels)
    recs{end+1} = sprintf('Found %d parallel patterns for potential optimization', numel(p.parallels));
end
if ~isempty(p.loops)
    recs{end+1} = sprintf('Found %d loop patterns - consider loop unrolling for performance', numel(p.loops));
end
if ~isempty(p.branches)
    recs{end+1} = sprintf('Found %d branch patterns - analyze probability distributions', numel(p.branches));
    highEntropy = 0;
    for k = 1:numel(p.branches)
        d = wf_calculate_branch_diversity(p.branches{k});
        if d.entropy > 1.0
            highEntropy = highEntropy + 1;
        end
    end
    if highEntropy > 0
        recs{end+1} = sprintf('%d branches have high entropy - consider load balancing', highEntropy);
    end
end
rr = analysis.statistics.updateStats.reductionRatio;
if rr > 0.1
    recs{end+1} = sprintf('Workflow complexity reduced by %d%% through pattern optimization', fix(rr * 100));
end
end
