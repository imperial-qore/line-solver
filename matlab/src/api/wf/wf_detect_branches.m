function branches = wf_detect_branches(linkMatrix, serviceNodes, joinNodes)
% BRANCHES = WF_DETECT_BRANCHES(LINKMATRIX, SERVICENODES, JOINNODES)
%
% Detect probabilistic branch patterns. A node with more than one service
% successor is a branch point; its service successors are the branches, kept
% when there are at least two and their probabilities sum to 1 within 0.01.
% BRANCHES is a cell array of structs with fields
%
%   branchNodes     row vector of the branch (service) nodes
%   probabilities   row vector of their probabilities
%   forkNode        the branch point
%   joinNode        the common node reachable from every branch (a join node in
%                   preference, else the smallest such node), [] when none
%
% Node ids are 1-based here (0-based in the JAR, Python and C++ twins). When
% several common join candidates exist the smallest id is taken, which is the
% order the reference sets iterate in for small ids.
%
% Twins: python line_solver.api.wf.detect_branches, JAR
% jline.api.wf.Wf_branch_detector.detectBranches, C++
% line/api/wf/wf_branch_detector.h. Based on AUTO_Branch_Detector.m of the MDN
% toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

branches = {};
if isempty(linkMatrix)
    return;
end
% Branch points in order of first appearance as a link start.
starts = unique(linkMatrix(:,1), 'stable')';
for node = starts
    rows = find(linkMatrix(:,1) == node);
    if numel(rows) <= 1
        continue;
    end
    targets = linkMatrix(rows, 2)';
    isSvc = ismember(targets, serviceNodes);
    if sum(isSvc) <= 1
        continue;
    end
    pattern = analyze_branch_pattern(node, linkMatrix(rows(isSvc), 2:3), linkMatrix, joinNodes);
    if ~isempty(pattern) && numel(pattern.branchNodes) > 1
        branches{end+1} = pattern; %#ok<AGROW>
    end
end
end

function pattern = analyze_branch_pattern(branchPoint, targetProb, L, joinNodes)
pattern = [];
if size(targetProb,1) < 2
    return;
end
nodes = targetProb(:,1)';
probs = targetProb(:,2)';
joinNode = find_common_join_point(nodes, L, joinNodes);
if abs(sum(probs) - 1.0) > 0.01
    return;
end
pattern = struct('branchNodes', nodes, 'probabilities', probs, ...
    'forkNode', branchPoint, 'joinNode', joinNode);
end

function j = find_common_join_point(branchNodes, L, joinNodes)
common = find_reachable(branchNodes(1), L, joinNodes);
for k = 2:numel(branchNodes)
    common = intersect(common, find_reachable(branchNodes(k), L, joinNodes));
end
jp = intersect(common, joinNodes);
if ~isempty(jp)
    j = min(jp);
elseif ~isempty(common)
    j = min(common);
else
    j = [];
end
end

function reach = find_reachable(startNode, L, stopSet)
reach = [];
queue = startNode;
visited = [];
while ~isempty(queue)
    cur = queue(1);
    queue(1) = [];
    if any(visited == cur)
        continue;
    end
    visited(end+1) = cur; %#ok<AGROW>
    for nb = L(L(:,1) == cur, 2)'
        reach(end+1) = nb; %#ok<AGROW>
        if ~any(stopSet == nb)
            queue(end+1) = nb; %#ok<AGROW>
        end
    end
end
reach = unique(reach);
end
