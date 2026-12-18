function updated = wf_update_patterns(linkMatrix, serviceNodes, forkNodes, joinNodes, routerNodes, serviceParams)
% UPDATED = WF_UPDATE_PATTERNS(LINKMATRIX, SERVICENODES, FORKNODES, JOINNODES, ROUTERNODES, SERVICEPARAMS)
%
% Collapse the detected workflow patterns and convolve their service laws.
% Sequences, parallels, loops and branches are detected and collapsed in that
% order, each stage re-detecting on the link matrix the previous stage produced.
%
% LINKMATRIX is the m x 3 link matrix [start, end, probability] (1-based node
% ids here, 0-based in the JAR, Python and C++ twins). SERVICEPARAMS is a
% containers.Map (KeyType double, ValueType any) from service node id to a
% struct with fields alpha (row vector) and T (square matrix), the phase-type
% representation of its service law; the map passed in is not modified.
% UPDATED is a struct with fields
%
%   linkMatrix          the collapsed link matrix
%   serviceParameters   containers.Map of the surviving service laws
%
% The four convolutions act on representations (alpha, T) that need not be
% proper phase types: alpha may sum below one, and the deficit 1 - alpha*e is
% an instantaneous completion.
%   Sequence  alpha = [a1, (1-a1*e1)*a2],   T = [T1, (-T1*e1)*a2; 0, T2].
%   Parallel  (maximum of the durations)
%             alpha = [kron(a1,a2), (1-a2*e2)*a1, (1-a1*e1)*a2],
%             T = [kron(T1,I)+kron(I,T2), kron(I,-T2*e2), kron(-T1*e1,I);
%                  0, T1, 0; 0, 0, T2].
%   Loop      geometric repetition with probability p, T <- T + p*(-T*e)*alpha
%             (identity for p outside (0,1)).
%   Branch    alpha = [p1*a1, p2*a2, ...] over a block-diagonal T, the
%             probabilities renormalized (uniform when they sum to zero).
%
% As in the Python, JAR and C++ twins, the fork/join search of the parallel
% stage returns nothing, so the parallel stage never collapses a pattern. The
% parallel convolution is implemented (with the Kronecker blocks laid out
% as in the C++ twin) and reached as soon as that search finds a pair.
%
% Twins: python line_solver.api.wf.update_patterns, JAR
% jline.api.wf.Wf_pattern_updater.updatePatterns, C++
% line/api/wf/wf_pattern_updater.h. Based on AUTO_Pattern_Update.m of the MDN
% toolbox and the APH convolution algebra of the KPC toolbox (aph_simplify.m).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ZERO = 1e-10;
m = linkMatrix;
params = copy_params(serviceParams);

% Step 1: sequences
sequences = wf_detect_sequences(m, serviceNodes);
if ~isempty(sequences)
    drop = [];
    for i = 1:size(m,1)
        if ismember(m(i,1), serviceNodes) && ismember(m(i,2), serviceNodes)
            for s = 1:numel(sequences)
                seq = sequences{s};
                for j = 1:(numel(seq)-1)
                    if seq(j) == m(i,1) && seq(j+1) == m(i,2)
                        drop(end+1) = i; %#ok<AGROW>
                        break;
                    end
                end
            end
        end
    end
    m = remove_rows(m, drop);
    for s = 1:numel(sequences)
        seq = sequences{s};
        if numel(seq) >= 2
            m = replace_node(m, seq(end), seq(1));
            params(seq(1)) = convolve_sequence(collect_params(seq, params));
            for i = 2:numel(seq)
                if isKey(params, seq(i))
                    remove(params, seq(i));
                end
            end
        end
    end
end

% Step 2: parallels
parallels = wf_detect_parallel(m, serviceNodes, forkNodes, joinNodes);
for p = 1:numel(parallels)
    par = parallels{p};
    if numel(par) >= 2
        [forkNode, joinNode] = find_fork_join_for_parallel(m, par, serviceNodes, forkNodes, joinNodes);
        if ~isempty(forkNode) && ~isempty(joinNode)
            if isempty(m)
                drop = [];
            else
                drop = find(ismember(m(:,1), par) | ismember(m(:,2), par))';
            end
            m = remove_rows(m, drop);
            m = replace_node(m, forkNode, par(1));
            m = replace_node(m, joinNode, par(1));
            params(par(1)) = convolve_parallel(collect_params(par, params));
            for i = 2:numel(par)
                if isKey(params, par(i))
                    remove(params, par(i));
                end
            end
        end
    end
end

% Step 3: loops
loops = wf_detect_loops(m, serviceNodes, routerNodes, joinNodes);
for l = 1:numel(loops)
    loopNode = loops(l);
    loopProb = wf_get_loop_probability(loopNode, m, routerNodes);
    if loopProb > ZERO
        routers = [];
        for i = 1:size(m,1)
            a = m(i,1);
            b = m(i,2);
            if (a == loopNode && any(routerNodes == b)) || (b == loopNode && any(routerNodes == a))
                if any(routerNodes == a)
                    routers(end+1) = a; %#ok<AGROW>
                end
                if any(routerNodes == b)
                    routers(end+1) = b; %#ok<AGROW>
                end
            end
        end
        routers = unique(routers);
        drop = [];
        for i = 1:size(m,1)
            a = m(i,1);
            b = m(i,2);
            if (a == loopNode && any(routers == b)) || (b == loopNode && any(routers == a)) || ...
                    (any(routers == a) && b == loopNode)
                drop(end+1) = i; %#ok<AGROW>
            end
        end
        m = remove_rows(m, drop);
        for r = routers
            m = replace_node(m, r, loopNode);
        end
        if ~isempty(m)
            m(m(:,1) == loopNode, 3) = 1.0;
        end
        if isKey(params, loopNode)
            params(loopNode) = convolve_loop(params(loopNode), loopProb);
        end
    end
end

% Step 4: branches
branches = wf_detect_branches(m, serviceNodes, joinNodes);
for b = 1:numel(branches)
    br = branches{b};
    if numel(br.branchNodes) >= 2 && ~isempty(br.forkNode)
        first = br.branchNodes(1);
        if isempty(m)
            drop = [];
        else
            drop = find(ismember(m(:,1), br.branchNodes) | ismember(m(:,2), br.branchNodes))';
        end
        m = remove_rows(m, drop);
        m = replace_node(m, br.forkNode, first);
        if ~isempty(br.joinNode)
            m = replace_node(m, br.joinNode, first);
        end
        params(first) = convolve_branches(collect_params(br.branchNodes, params), br.probabilities);
        for i = 2:numel(br.branchNodes)
            if isKey(params, br.branchNodes(i))
                remove(params, br.branchNodes(i));
            end
        end
    end
end

updated = struct('linkMatrix', m, 'serviceParameters', params);
end

function p = copy_params(sp)
p = containers.Map('KeyType', 'double', 'ValueType', 'any');
k = keys(sp);
for i = 1:numel(k)
    p(k{i}) = sp(k{i});
end
end

function list = collect_params(nodes, params)
% The service laws of NODES that have one, in node order.
list = {};
for i = 1:numel(nodes)
    if isKey(params, nodes(i))
        list{end+1} = params(nodes(i)); %#ok<AGROW>
    end
end
end

function m = remove_rows(m, rows)
if isempty(rows) || isempty(m)
    return;
end
rows = unique(rows);
rows = rows(rows >= 1 & rows <= size(m,1));
m(rows,:) = [];
end

function m = replace_node(m, oldNode, newNode)
if isempty(m)
    return;
end
m(m(:,1) == oldNode, 1) = newNode;
m(m(:,2) == oldNode, 2) = newNode;
end

function sp = unit_params()
sp = struct('alpha', 1, 'T', 0);
end

function sp = convolve_sequence(list)
if isempty(list)
    sp = unit_params();
    return;
end
if numel(list) == 1
    sp = list{1};
    return;
end
alpha = list{1}.alpha(:)';
T = list{1}.T;
for i = 2:numel(list)
    a2 = list{i}.alpha(:)';
    T2 = list{i}.T;
    o1 = numel(alpha);
    o2 = numel(a2);
    exitProb = 1.0 - sum(alpha);
    exitRate = -T * ones(o1, 1);
    newAlpha = [alpha, exitProb * a2];
    newT = [T, exitRate * a2; zeros(o2, o1), T2];
    alpha = newAlpha;
    T = newT;
end
sp = struct('alpha', alpha, 'T', T);
end

function [forkNode, joinNode] = find_fork_join_for_parallel(m, par, serviceNodes, forkNodes, joinNodes)
% The fork and join bracketing a parallel pattern: the first pair, fork-major
% and join-minor, that wf_detect_parallel reports for exactly this service set
% on the CURRENT matrix. An earlier collapse may have rewired the edges, so a
% pattern no pair produces any more is left alone (empty outputs).
forkNode = [];
joinNode = [];
if isempty(m)
    return;
end
[pats, pairs] = wf_detect_parallel(m, serviceNodes, forkNodes, joinNodes);
target = unique(par(:)');
for k = 1:numel(pats)
    if isequal(unique(pats{k}(:)'), target)
        forkNode = pairs(k, 1);
        joinNode = pairs(k, 2);
        return;
    end
end
end

function sp = convolve_parallel(list)
% Maximum of the durations (fork-join).
if isempty(list)
    sp = unit_params();
    return;
end
if numel(list) == 1
    sp = list{1};
    return;
end
alpha = list{1}.alpha(:)';
T = list{1}.T;
for i = 2:numel(list)
    a2 = list{i}.alpha(:)';
    T2 = list{i}.T;
    o1 = numel(alpha);
    o2 = numel(a2);
    exit1 = 1.0 - sum(alpha);
    exit2 = 1.0 - sum(a2);
    r1 = -T * ones(o1, 1);
    r2 = -T2 * ones(o2, 1);
    newAlpha = [kron(alpha, a2), exit2 * alpha, exit1 * a2];
    b11 = kron(T, eye(o2)) + kron(eye(o1), T2);
    b12 = kron(eye(o1), r2);
    b13 = kron(r1, eye(o2));
    newT = [b11, b12, b13; ...
            zeros(o1, o1*o2), T, zeros(o1, o2); ...
            zeros(o2, o1*o2), zeros(o2, o1), T2];
    alpha = newAlpha;
    T = newT;
end
sp = struct('alpha', alpha, 'T', T);
end

function sp = convolve_loop(sp, p)
if p <= 0 || p >= 1
    return;
end
alpha = sp.alpha(:)';
T = sp.T;
exitRate = -T * ones(numel(alpha), 1);
sp = struct('alpha', alpha, 'T', T + p * (exitRate * alpha));
end

function sp = convolve_branches(list, probs)
if isempty(list)
    sp = unit_params();
    return;
end
if numel(list) == 1
    sp = list{1};
    return;
end
probs = probs(:)';
total = sum(probs);
if total > 0
    probs = probs / total;
else
    probs = ones(1, numel(list)) / numel(list);
end
n = min(numel(list), numel(probs));
alpha = [];
sizes = zeros(1, n);
for k = 1:n
    a = list{k}.alpha(:)';
    alpha = [alpha, probs(k) * a]; %#ok<AGROW>
    sizes(k) = numel(a);
end
T = zeros(sum(sizes));
off = 0;
for k = 1:n
    T(off+1:off+sizes(k), off+1:off+sizes(k)) = list{k}.T;
    off = off + sizes(k);
end
sp = struct('alpha', alpha, 'T', T);
end
