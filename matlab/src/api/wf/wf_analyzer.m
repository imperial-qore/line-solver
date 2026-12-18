function analysis = wf_analyzer(source)
% ANALYSIS = WF_ANALYZER(SOURCE)
%
% Workflow analysis: detect every pattern (sequences, parallels, loops,
% branches), collapse them with WF_UPDATE_PATTERNS and report the two
% complexities. SOURCE is one of
%
%   a Network        the workflow is read from getLinkedRoutingMatrix (one link
%                    per node pair, the class pairs summed and each source row
%                    renormalized, kept above 1e-10, as the C++ twin does),
%                    Queue and Delay nodes are service nodes, Fork and Join
%                    their own kinds, Router and ClassSwitch routers, and each
%                    service node gets the declared law of its first enabled
%                    class (alpha = map_pie, T = D0), as the C++ twin reads
%                    sn.proc; a node with every class disabled keeps the unit
%                    exponential (alpha=1, T=-1)
%   an m x 3 matrix a link matrix [start, end, probability]; no node is
%                    classified (as in the Python twin)
%   a struct         a hand-built representation with fields linkMatrix,
%                    serviceNodes, forkNodes, joinNodes, routerNodes and
%                    serviceParameters (a containers.Map from node id to a
%                    struct alpha, T)
%
% Node ids are 1-based here (0-based in the JAR, Python and C++ twins).
% ANALYSIS is a struct with fields
%
%   originalWorkflow   the representation struct above
%   detectedPatterns   struct with sequences, parallels (cell arrays of node
%                      vectors), loops (node vector) and branches (cell array of
%                      WF_DETECT_BRANCHES structs)
%   optimizedWorkflow  the WF_UPDATE_PATTERNS result
%   statistics         struct with sequenceStats, parallelStats, loopStats,
%                      branchStats, updateStats, originalComplexity and
%                      optimizedComplexity
%
% See also WF_GET_OPTIMIZATION_RECOMMENDATIONS, WF_VALIDATE_ANALYSIS.
%
% Twins: python line_solver.api.wf.WfAnalyzer, JAR
% jline.api.wf.Wf_analyzer, C++ line/api/wf/wf_analyzer.h. Based on
% Wf_analyzer.kt of the MDN toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isstruct(source)
    rep = source;
elseif isnumeric(source)
    rep = struct('linkMatrix', source, 'serviceNodes', [], 'forkNodes', [], ...
        'joinNodes', [], 'routerNodes', [], ...
        'serviceParameters', containers.Map('KeyType', 'double', 'ValueType', 'any'));
else
    rep = network_to_workflow(source);
end
if isempty(rep.linkMatrix)
    rep.linkMatrix = zeros(0, 3);
end

patterns = struct();
patterns.sequences = wf_detect_sequences(rep.linkMatrix, rep.serviceNodes);
patterns.parallels = wf_detect_parallel(rep.linkMatrix, rep.serviceNodes, rep.forkNodes, rep.joinNodes);
patterns.loops = wf_detect_loops(rep.linkMatrix, rep.serviceNodes, rep.routerNodes, rep.joinNodes);
patterns.branches = wf_detect_branches(rep.linkMatrix, rep.serviceNodes, rep.joinNodes);

optimized = wf_update_patterns(rep.linkMatrix, rep.serviceNodes, rep.forkNodes, ...
    rep.joinNodes, rep.routerNodes, rep.serviceParameters);

stats = struct();
stats.sequenceStats = wf_get_sequence_stats(patterns.sequences);
stats.parallelStats = wf_get_parallel_stats(patterns.parallels);
stats.loopStats = wf_get_loop_stats(patterns.loops, rep.linkMatrix, rep.routerNodes);
stats.branchStats = wf_get_branch_stats(patterns.branches);
stats.updateStats = wf_get_update_stats(rep.linkMatrix, optimized);
stats.originalComplexity = workflow_complexity(rep);
stats.optimizedComplexity = optimized_complexity(optimized);

analysis = struct('originalWorkflow', rep, 'detectedPatterns', patterns, ...
    'optimizedWorkflow', optimized, 'statistics', stats);
end

function rep = network_to_workflow(model)
ZERO = 1e-10;
nodes = model.getNodes();
P = model.getLinkedRoutingMatrix();
links = zeros(0, 3);
% ONE LINK PER NODE PAIR: the class pairs (r,s) are summed into a node-level
% routing and each source row renormalized, as the C++ twin does from
% sn.rtnodes. Listing every (r,s) block separately would repeat each fork or
% branch row once per class pair, so on a 2-class network the probabilities
% out of a node would sum to ~2 and break the branch analysis.
if ~isempty(P)
    nn = numel(nodes);
    agg = zeros(nn, nn);
    for r = 1:size(P, 1)
        for s = 1:size(P, 2)
            M = P{r, s};
            if isempty(M)
                continue;
            end
            agg(1:size(M, 1), 1:size(M, 2)) = agg(1:size(M, 1), 1:size(M, 2)) + full(M);
        end
    end
    rowsum = sum(agg, 2);
    agg(agg <= ZERO) = 0;
    for i = 1:nn
        if rowsum(i) > ZERO
            agg(i, :) = agg(i, :) / rowsum(i);
        else
            agg(i, :) = 0;
        end
    end
    % row-major order, as the references walk the matrix
    [jj, ii, vv] = find(agg.');
    links = [ii(:), jj(:), vv(:)];
end
serviceNodes = [];
forkNodes = [];
joinNodes = [];
routerNodes = [];
for i = 1:numel(nodes)
    node = nodes{i};
    if isa(node, 'Queue') || isa(node, 'Delay')
        serviceNodes(end+1) = i; %#ok<AGROW>
    elseif isa(node, 'Fork')
        forkNodes(end+1) = i; %#ok<AGROW>
    elseif isa(node, 'Join')
        joinNodes(end+1) = i; %#ok<AGROW>
    elseif isa(node, 'Router') || isa(node, 'ClassSwitch')
        routerNodes(end+1) = i; %#ok<AGROW>
    end
end
params = containers.Map('KeyType', 'double', 'ValueType', 'any');
sn = model.getStruct();
for i = serviceNodes
    p = struct('alpha', 1, 'T', -1);
    ist = sn.nodeToStation(i);
    if ~isnan(ist) && ist >= 1
        for r = 1:sn.nclasses
            if sn.procid(ist, r) == ProcessType.DISABLED
                continue;
            end
            PH = sn.proc{ist}{r};
            if isempty(PH) || numel(PH) < 2 || isempty(PH{1}) || any(~isfinite(PH{1}(:)))
                continue;
            end
            p = struct('alpha', map_pie(PH), 'T', PH{1});
            break;
        end
    end
    params(i) = p;
end
rep = struct('linkMatrix', links, 'serviceNodes', serviceNodes, ...
    'forkNodes', forkNodes, 'joinNodes', joinNodes, 'routerNodes', routerNodes, ...
    'serviceParameters', params);
end

function c = workflow_complexity(rep)
L = rep.linkMatrix;
c = struct();
c.totalNodes = numel(rep.serviceNodes) + numel(rep.forkNodes) + numel(rep.joinNodes) + numel(rep.routerNodes);
c.totalLinks = size(L, 1);
c.serviceNodes = numel(rep.serviceNodes);
c.controlNodes = numel(rep.forkNodes) + numel(rep.joinNodes) + numel(rep.routerNodes);
c.connectedNodes = numel(unique([L(:,1); L(:,2)]));
ends = [L(:,1); L(:,2)];
if isempty(ends)
    c.avgDegree = 0.0;
else
    u = unique(ends);
    deg = zeros(size(u));
    for k = 1:numel(u)
        deg(k) = sum(ends == u(k));
    end
    c.avgDegree = mean(deg);
end
end

function c = optimized_complexity(opt)
L = opt.linkMatrix;
c = struct();
c.totalNodes = opt.serviceParameters.Count;
c.totalLinks = size(L, 1);
if isempty(L)
    c.connectedNodes = 0;
else
    c.connectedNodes = numel(unique([L(:,1); L(:,2)]));
end
end
