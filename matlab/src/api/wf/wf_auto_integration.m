function rec = wf_auto_integration(source, options) %#ok<INUSD>
% REC = WF_AUTO_INTEGRATION(SOURCE, OPTIONS)
%
% Workflow-aware solver selection: a base recommendation from the model (single
% or multiple chains, job counts, SN_HAS_PRODUCT_FORM) is adjusted with the patterns WF_ANALYZER
% finds. SOURCE is anything WF_ANALYZER accepts; only a Network supplies the
% model characteristics of the base recommendation, otherwise the base is 'MVA'.
% OPTIONS is accepted for signature compatibility and unused, as in the twins.
%
% REC is a struct with fields recommendedSolver, confidence, reasoning (cell
% array of char), workflowFeatures (struct) and alternativeSolvers (cell array,
% at most three).
%
% See also WF_GET_OPTIMIZATION_INSIGHTS, WF_VALIDATE_WORKFLOW_ENHANCEMENT.
%
% Twins: python line_solver.api.wf.WfAutoIntegration, JAR
% jline.api.wf.Wf_auto_integration, C++ line/api/wf/wf_auto_integration.h.
% Based on Wf_auto_integration.kt of the MDN toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

analysis = wf_analyzer(source);
features = extract_workflow_features(analysis);
base = base_recommendation(source);
rec = enhance_recommendation(base, features);
end

function features = extract_workflow_features(analysis)
patterns = analysis.detectedPatterns;
oc = analysis.statistics.originalComplexity;
pc = analysis.statistics.optimizedComplexity;
features = struct();
features.hasSequencePatterns = ~isempty(patterns.sequences);
features.hasParallelPatterns = ~isempty(patterns.parallels);
features.hasLoopPatterns = ~isempty(patterns.loops);
features.hasBranchPatterns = ~isempty(patterns.branches);
features.numSequences = numel(patterns.sequences);
features.numParallels = numel(patterns.parallels);
features.numLoops = numel(patterns.loops);
features.numBranches = numel(patterns.branches);
features.originalNodeCount = oc.totalNodes;
features.originalLinkCount = oc.totalLinks;
features.optimizedNodeCount = pc.totalNodes;
features.optimizedLinkCount = pc.totalLinks;
if ~isempty(patterns.sequences)
    len = cellfun(@numel, patterns.sequences);
    features.avgSequenceLength = mean(len);
    features.maxSequenceLength = max(len);
end
if ~isempty(patterns.parallels)
    sz = cellfun(@numel, patterns.parallels);
    features.avgParallelism = mean(sz);
    features.maxParallelism = max(sz);
end
if ~isempty(patterns.loops)
    features.avgLoopProbability = analysis.statistics.loopStats.avgLoopProbability;
    features.maxLoopProbability = analysis.statistics.loopStats.maxLoopProbability;
end
if ~isempty(patterns.branches)
    features.avgBranches = analysis.statistics.branchStats.avgBranches;
    features.maxBranches = analysis.statistics.branchStats.maxBranches;
    ent = zeros(1, numel(patterns.branches));
    for k = 1:numel(patterns.branches)
        ent(k) = wf_calculate_branch_diversity(patterns.branches{k}).entropy;
    end
    features.avgBranchEntropy = mean(ent);
end
end

function base = base_recommendation(source)
if isstruct(source) || isnumeric(source) || isempty(source)
    base = 'MVA';
    return;
end
nchains = source.getNumberOfChains();
hasSingleChain = (nchains == 1);
hasMultiChain = (nchains > 1);
sn = source.getStruct();
njobs = sn.njobs(:);
totalJobs = sum(njobs(isfinite(njobs)));
avgJobsPerChain = totalJobs / max(1, nchains);
hasProductForm = sn_has_product_form(sn);   % ModelAnalyzer.hasProductForm in the twins
if hasSingleChain
    base = 'NC';
elseif hasMultiChain && hasProductForm && totalJobs < 10
    base = 'NC';
elseif hasMultiChain && hasProductForm && avgJobsPerChain < 30
    base = 'MVA';
elseif hasMultiChain && avgJobsPerChain > 30
    base = 'FLUID';
else
    base = 'MVA';
end
end

function rec = enhance_recommendation(base, f)
reasoning = {};
alternatives = {};
final = base;
confidence = 0.7;

if f.hasSequencePatterns
    reasoning{end+1} = 'Detected sequence patterns - suitable for analytical methods';
    confidence = confidence + 0.1;
    if getf(f, 'maxSequenceLength', 0) > 10
        reasoning{end+1} = 'Long sequences detected - consider FLUID approximation';
        if strcmp(final, 'MVA')
            alternatives{end+1} = 'FLUID';
        end
    end
end

if f.hasParallelPatterns
    reasoning{end+1} = 'Detected parallel patterns - fork-join structures present';
    if getf(f, 'maxParallelism', 0) > 5
        reasoning{end+1} = 'High parallelism detected - exact methods may be computationally expensive';
        if any(strcmp(final, {'NC', 'MVA'}))
            final = 'SSA';
            reasoning{end+1} = 'Switching to SSA for high-parallelism workflow';
        end
        alternatives{end+1} = 'JMT';
    else
        confidence = confidence + 0.05;
    end
end

if f.hasLoopPatterns
    avgp = getf(f, 'avgLoopProbability', 0.0);
    maxp = getf(f, 'maxLoopProbability', 0.0);
    reasoning{end+1} = sprintf('Detected loop patterns with avg probability %.2f', avgp);
    if maxp > 0.8
        reasoning{end+1} = 'High loop probability detected - may cause numerical instability';
        confidence = confidence - 0.1;
        if any(strcmp(final, {'NC', 'MVA'}))
            alternatives{end+1} = 'SSA';
            alternatives{end+1} = 'FLUID';
        end
    elseif maxp > 0.5
        reasoning{end+1} = 'Moderate loop probability - analytical methods suitable';
        confidence = confidence + 0.05;
    end
end

if f.hasBranchPatterns
    avgEnt = getf(f, 'avgBranchEntropy', 0.0);
    maxBr = getf(f, 'maxBranches', 0);
    reasoning{end+1} = sprintf('Detected branch patterns with avg entropy %.2f', avgEnt);
    if avgEnt > 1.5
        reasoning{end+1} = 'High branching entropy - complex decision structure';
        if maxBr > 5
            reasoning{end+1} = 'Many branches detected - consider simulation methods';
            alternatives{end+1} = 'JMT';
            alternatives{end+1} = 'SSA';
        end
    end
    if avgEnt < 0.5
        reasoning{end+1} = 'Low branching entropy - deterministic-like behavior';
        confidence = confidence + 0.1;
    end
end

origNodes = f.originalNodeCount;
optNodes = f.optimizedNodeCount;
if origNodes > optNodes && origNodes > 0
    reduction = (origNodes - optNodes) / origNodes;
    reasoning{end+1} = sprintf('Workflow complexity reduced by %d%% through pattern optimization', fix(reduction * 100));
    confidence = confidence + 0.1;
end
if optNodes > 50
    reasoning{end+1} = 'Large optimized workflow - consider approximation methods';
    if strcmp(final, 'NC')
        final = 'MVA';
        reasoning{end+1} = 'Switching from NC to MVA for large workflow';
    end
    alternatives{end+1} = 'FLUID';
end

confidence = min(1.0, max(0.1, confidence));

standard = {'MVA', 'NC', 'SSA', 'FLUID', 'JMT', 'CTMC'};
for k = 1:numel(standard)
    if ~strcmp(standard{k}, final) && ~any(strcmp(standard{k}, alternatives))
        alternatives{end+1} = standard{k}; %#ok<AGROW>
    end
end
alternatives = alternatives(1:min(3, numel(alternatives)));

rec = struct('recommendedSolver', final, 'confidence', confidence, ...
    'reasoning', {reasoning}, 'workflowFeatures', f, 'alternativeSolvers', {alternatives});
end

function v = getf(s, name, default)
if isfield(s, name)
    v = s.(name);
else
    v = default;
end
end
