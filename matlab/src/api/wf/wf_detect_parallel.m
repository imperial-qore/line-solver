function [patterns, pairs] = wf_detect_parallel(linkMatrix, serviceNodes, forkNodes, joinNodes)
% [PATTERNS, PAIRS] = WF_DETECT_PARALLEL(LINKMATRIX, SERVICENODES, FORKNODES, JOINNODES)
%
% Detect parallel (fork-join) patterns in a workflow. For every fork/join pair
% joined by more than one path (paths through other forks or joins are not
% followed), the service nodes lying on a path from the fork to the join are one
% pattern. PATTERNS is a cell array of ascending row vectors of service nodes;
% only patterns with at least two service nodes are kept. PAIRS (K x 2) holds
% the [fork, join] that produced each of the K patterns, row for row. Node ids are 1-based
% here (0-based in the JAR, Python and C++ twins).
%
% Twins: python line_solver.api.wf.detect_parallel, JAR
% jline.api.wf.Wf_parallel_detector.detectParallel, C++
% line/api/wf/wf_parallel_detector.h. Based on AUTO_Parallel_Detector.m of the
% MDN toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

patterns = {};
pairs = zeros(0, 2);
forkNodes = forkNodes(:)';
joinNodes = joinNodes(:)';
for fork = forkNodes
    for join = joinNodes
        if ~is_valid_fork_join_pair(fork, join, linkMatrix, forkNodes, joinNodes)
            continue;
        end
        services = find_parallel_services(linkMatrix, serviceNodes, fork, join);
        if numel(services) > 1
            patterns{end+1} = services; %#ok<AGROW>
            pairs(end+1, :) = [fork, join]; %#ok<AGROW>
        end
    end
end
end

function ok = is_valid_fork_join_pair(fork, join, L, forkNodes, joinNodes)
% BFS counting the paths from FORK to JOIN, never entering another fork/join.
queue = fork;
visited = [];
pc = containers.Map('KeyType','double','ValueType','double');
pc(fork) = 1;
while ~isempty(queue)
    cur = queue(1);
    queue(1) = [];
    if any(visited == cur)
        continue;
    end
    visited(end+1) = cur; %#ok<AGROW>
    nb = succ(L, cur);
    for neighbor = nb
        if neighbor == join
            pc(join) = getpc(pc, join) + getpc(pc, cur);
        elseif ~any(visited == neighbor) && ~any(forkNodes == neighbor) && ~any(joinNodes == neighbor)
            queue(end+1) = neighbor; %#ok<AGROW>
            pc(neighbor) = getpc(pc, neighbor) + getpc(pc, cur);
        end
    end
end
ok = getpc(pc, join) > 1;
end

function v = getpc(pc, k)
if isKey(pc, k)
    v = pc(k);
else
    v = 0;
end
end

function nb = succ(L, node)
% Successors of NODE, in link order, as a row vector.
if isempty(L)
    nb = zeros(1,0);
else
    nb = L(L(:,1) == node, 2)';
end
end

function services = find_parallel_services(L, serviceNodes, fork, join)
% Service nodes reachable from the fork that can also reach the join.
fromFork = find_reachable(L, fork, join);
toJoin = find_can_reach(L, join, fork);
both = intersect(fromFork, toJoin);
services = both(ismember(both, serviceNodes));
services = services(:)';
end

function reach = find_reachable(L, startNode, endNode)
reach = [];
if isempty(L)
    return;
end
queue = startNode;
visited = [];
while ~isempty(queue)
    cur = queue(1);
    queue(1) = [];
    if any(visited == cur) || cur == endNode
        continue;
    end
    visited(end+1) = cur; %#ok<AGROW>
    for e = L(L(:,1) == cur & L(:,2) ~= endNode, 2)'
        reach(end+1) = e; %#ok<AGROW>
        queue(end+1) = e; %#ok<AGROW>
    end
end
reach = unique(reach);
end

function can = find_can_reach(L, targetNode, startNode)
can = [];
if isempty(L)
    return;
end
queue = targetNode;
visited = [];
while ~isempty(queue)
    cur = queue(1);
    queue(1) = [];
    if any(visited == cur) || cur == startNode
        continue;
    end
    visited(end+1) = cur; %#ok<AGROW>
    for p = L(L(:,2) == cur & L(:,1) ~= startNode, 1)'
        can(end+1) = p; %#ok<AGROW>
        queue(end+1) = p; %#ok<AGROW>
    end
end
can = unique(can);
end
