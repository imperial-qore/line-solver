function out = workflow_manager(source, action, arg)
% OUT = WORKFLOW_MANAGER(SOURCE, ACTION, ARG)
%
% Facade for workflow management in LINE: pattern analysis, workflow-aware
% solver selection, optimization advice, complexity reports, solver
% benchmarking, export and validation. SOURCE is anything WF_ANALYZER accepts
% (a Network, an m x 3 link matrix or a representation struct); the solver
% benchmark and the Network checks of the validation need a Network.
%
% ACTION selects the operation (the methods of the Python and JAR
% WorkflowManager):
%
%   'analyze'          (default) struct with patternAnalysis (the WF_ANALYZER
%                      result), solverRecommendation (WF_AUTO_INTEGRATION),
%                      optimizationInsights and performanceMetrics
%   'patterns'         the detectedPatterns struct of the analysis
%   'recommendations'  cell array of optimization recommendations
%   'complexity'       the complexity report struct (originalMetrics,
%                      optimizedMetrics, patternComplexity,
%                      overallComplexityScore, complexityLevel)
%   'benchmark'        struct keyed by solver name, ARG a cellstr of solver
%                      names (default MVA, NC, SSA, FLUID); each entry has
%                      success and solveTime in ms or an error message
%   'export'           char, ARG one of 'JSON', 'CSV', 'SUMMARY' (default)
%   'validate'         struct with isValid, issues, nodeCount, hasRouting
%
% See also WF_QUICK_ANALYSIS, WF_GET_OPTIMAL_SOLVER, WF_ANALYZER.
%
% Twins: python line_solver.api.wf.WorkflowManager, JAR
% jline.api.wf.WorkflowManager, C++ line/api/wf/workflow_manager.h. Based on
% WorkflowManager.kt of the MDN toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(action)
    action = 'analyze';
end
if nargin < 3
    arg = [];
end

switch lower(action)
    case 'analyze'
        out = analyze_workflow(source);
    case 'patterns'
        out = wf_analyzer(source).detectedPatterns;
    case 'recommendations'
        out = wf_get_optimization_recommendations(wf_analyzer(source));
    case 'complexity'
        out = complexity_report(wf_analyzer(source));
    case 'benchmark'
        if isempty(arg)
            arg = {'MVA', 'NC', 'SSA', 'FLUID'};
        end
        out = benchmark_solvers(source, arg);
    case 'export'
        if isempty(arg)
            arg = 'SUMMARY';
        end
        out = export_analysis(analyze_workflow(source), arg);
    case 'validate'
        out = validate_workflow(source);
    otherwise
        line_error('LINE:unsupported:Action', mfilename, 'Unsupported workflow_manager action: %s', action);
end
end

function result = analyze_workflow(source)
analysis = wf_analyzer(source);
rec = wf_auto_integration(source);
insights = wf_get_optimization_insights(analysis);
result = struct('patternAnalysis', analysis, 'solverRecommendation', rec, ...
    'optimizationInsights', insights, ...
    'performanceMetrics', performance_metrics(analysis, rec));
end

function m = performance_metrics(analysis, rec)
m = struct();
m.complexityReduction = analysis.statistics.updateStats.reductionRatio;
m.solverConfidence = rec.confidence;
p = analysis.detectedPatterns;
m.sequenceEfficiency = sequence_efficiency(p.sequences);
m.parallelEfficiency = parallel_efficiency(p.parallels);
m.loopEfficiency = loop_efficiency(p.loops, analysis.originalWorkflow.linkMatrix, ...
    analysis.originalWorkflow.routerNodes);
m.branchEfficiency = branch_efficiency(p.branches);
end

function e = sequence_efficiency(sequences)
if isempty(sequences)
    e = 1.0;
    return;
end
e = min(1.0, mean(cellfun(@numel, sequences)) / 5.0);
end

function e = parallel_efficiency(parallels)
if isempty(parallels)
    e = 1.0;
    return;
end
e = max(0.1, 1.0 - (mean(cellfun(@numel, parallels)) - 2.0) / 10.0);
end

function e = loop_efficiency(loops, linkMatrix, routerNodes)
% One minus the mean loop probability of the detected loops, each read off the
% link matrix by WF_GET_LOOP_PROBABILITY (as loopStats.avgLoopProbability).
if isempty(loops)
    e = 1.0;
    return;
end
probs = zeros(1, numel(loops));
for k = 1:numel(loops)
    probs(k) = wf_get_loop_probability(loops(k), linkMatrix, routerNodes);
end
e = 1.0 - mean(probs);
end

function e = branch_efficiency(branches)
if isempty(branches)
    e = 1.0;
    return;
end
ent = zeros(1, numel(branches));
for k = 1:numel(branches)
    ent(k) = wf_calculate_branch_diversity(branches{k}).normalizedEntropy;
end
e = mean(ent);
end

function report = complexity_report(analysis)
oc = analysis.statistics.originalComplexity;
pc = analysis.statistics.optimizedComplexity;
p = analysis.detectedPatterns;
report = struct();
report.originalMetrics = oc;
report.optimizedMetrics = pc;

pcx = struct();
seqLen = cellfun(@numel, p.sequences);
pcx.sequences = struct('count', numel(p.sequences), 'totalNodes', sum(seqLen), ...
    'complexity', sum(seqLen .^ 2));
parLen = cellfun(@numel, p.parallels);
pcx.parallels = struct('count', numel(p.parallels), 'totalNodes', sum(parLen), ...
    'complexity', sum(arrayfun(@factorial, parLen)));
pcx.loops = struct('count', numel(p.loops), 'complexity', numel(p.loops) * 10);
brLen = cellfun(@(b) numel(b.branchNodes), p.branches);
pcx.branches = struct('count', numel(p.branches), 'totalBranches', sum(brLen), ...
    'complexity', sum(brLen));
report.patternComplexity = pcx;

score = oc.totalNodes + oc.totalLinks * 0.5 + sum(seqLen .^ 2) * 0.1 ...
    + sum(arrayfun(@factorial, parLen)) * 0.2 + numel(p.loops) * 10 + sum(brLen) * 2;
report.overallComplexityScore = score;
if score < 10
    report.complexityLevel = 'LOW';
elseif score < 50
    report.complexityLevel = 'MEDIUM';
elseif score < 100
    report.complexityLevel = 'HIGH';
else
    report.complexityLevel = 'VERY_HIGH';
end
end

function results = benchmark_solvers(source, solvers)
results = struct();
if ischar(solvers)
    solvers = {solvers};
end
for k = 1:numel(solvers)
    name = solvers{k};
    key = matlab.lang.makeValidName(name);
    try
        solver = create_solver(source, name);
        if isempty(solver)
            results.(key) = struct('success', false, 'error', 'Solver not available');
            continue;
        end
        t0 = tic;
        QN = solver.getAvgQLen();
        ms = toc(t0) * 1000;
        r = struct('success', true, 'solveTime', ms, 'hasResults', ~isempty(QN));
        if ~isempty(QN)
            r.totalQueueLength = sum(QN(:));
            r.avgQueueLength = mean(QN(:));
        end
        results.(key) = r;
    catch err
        results.(key) = struct('success', false, 'error', err.message);
    end
end
end

function solver = create_solver(source, name)
solver = [];
if isstruct(source) || isnumeric(source)
    return;
end
switch lower(strtrim(name))
    case 'mva',            solver = SolverMVA(source);
    case 'ctmc',           solver = SolverCTMC(source);
    case {'fld', 'fluid'}, solver = SolverFLD(source);
    case 'ssa',            solver = SolverSSA(source);
    case 'jmt',            solver = SolverJMT(source);
    case 'nc',             solver = SolverNC(source);
    case 'mam',            solver = SolverMAM(source);
    case 'ldes',           solver = SolverLDES(source);
    case {'auto', 'line'}, solver = SolverAUTO(source);
end
end

function s = export_analysis(result, format)
p = result.patternAnalysis.detectedPatterns;
rec = result.solverRecommendation;
switch upper(format)
    case 'JSON'
        data = struct('solver_recommendation', rec.recommendedSolver, ...
            'confidence', rec.confidence, ...
            'patterns', struct('sequences', numel(p.sequences), 'parallels', numel(p.parallels), ...
            'loops', numel(p.loops), 'branches', numel(p.branches)));
        s = jsonencode(data, 'PrettyPrint', true);
    case 'CSV'
        lines = {'Metric,Value', ...
            sprintf('Recommended Solver,%s', rec.recommendedSolver), ...
            sprintf('Confidence,%g', rec.confidence), ...
            sprintf('Sequences,%d', numel(p.sequences)), ...
            sprintf('Parallels,%d', numel(p.parallels)), ...
            sprintf('Loops,%d', numel(p.loops)), ...
            sprintf('Branches,%d', numel(p.branches))};
        s = strjoin(lines, newline);
    case 'SUMMARY'
        lines = {'=== Workflow Analysis Summary ===', '', ...
            sprintf('Recommended Solver: %s', rec.recommendedSolver), ...
            sprintf('Confidence: %.2f', rec.confidence), '', ...
            'Detected Patterns:', ...
            sprintf('- Sequences: %d', numel(p.sequences)), ...
            sprintf('- Parallels: %d', numel(p.parallels)), ...
            sprintf('- Loops: %d', numel(p.loops)), ...
            sprintf('- Branches: %d', numel(p.branches)), '', 'Reasoning:'};
        for i = 1:numel(rec.reasoning)
            lines{end+1} = sprintf('%d. %s', i, rec.reasoning{i}); %#ok<AGROW>
        end
        s = strjoin(lines, newline);
    otherwise
        line_error('LINE:unsupported:Format', mfilename, 'Unsupported export format: %s', format);
end
end

function v = validate_workflow(source)
issues = {};
v = struct();
try
    isNet = ~(isstruct(source) || isnumeric(source));
    if isNet
        if isempty(source.getNodes())
            issues{end+1} = 'Network has no nodes';
        end
    else
        issues{end+1} = 'No network provided';
    end
    analysis = wf_analyzer(source);
    if ~wf_validate_analysis(analysis)
        issues{end+1} = 'Workflow analysis validation failed';
    end
    if ~wf_validate_workflow_enhancement(source)
        issues{end+1} = 'Workflow-enhanced solver selection validation failed';
    end
    v.isValid = isempty(issues);
    v.issues = issues;
    v.nodeCount = 0;
    v.hasRouting = false;
    if isNet
        v.nodeCount = numel(source.getNodes());
        P = source.getLinkedRoutingMatrix();
        v.hasRouting = ~isempty(P);
    end
catch err
    v = struct('isValid', false, 'issues', {{['Validation error: ' err.message]}});
end
end
