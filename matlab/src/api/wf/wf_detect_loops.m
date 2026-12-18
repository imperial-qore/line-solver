function loops = wf_detect_loops(linkMatrix, serviceNodes, routerNodes, joinNodes)
% LOOPS = WF_DETECT_LOOPS(LINKMATRIX, SERVICENODES, ROUTERNODES, JOINNODES)
%
% Detect loop patterns in a workflow. A service node is a simple loop when it
% feeds a router that feeds it back (service -> router -> service). When JOINNODES
% is given and non-empty, the service nodes of every strongly connected
% component of more than one node that also holds a router or a join are loops
% too. LOOPS is an ascending row vector of loop service nodes without
% duplicates. Node ids are 1-based here (0-based in the JAR, Python and C++
% twins).
%
% Twins: python line_solver.api.wf.detect_loops, JAR
% jline.api.wf.Wf_loop_detector.detectLoops, C++ line/api/wf/wf_loop_detector.h.
% Based on AUTO_Loop_Detector.m of the MDN toolbox.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4
    joinNodes = [];
end
loops = [];
for s = serviceNodes(:)'
    if is_in_simple_loop(s, linkMatrix, routerNodes)
        loops(end+1) = s; %#ok<AGROW>
    end
end
if ~isempty(joinNodes)
    loops = [loops, find_complex_loops(linkMatrix, serviceNodes, routerNodes, joinNodes)];
end
loops = unique(loops);
loops = loops(:)';
end

function ok = is_in_simple_loop(node, L, routerNodes)
ok = false;
if isempty(L)
    return;
end
for r = L(L(:,1) == node, 2)'
    if any(routerNodes == r)
        if any(L(:,1) == r & L(:,2) == node)
            ok = true;
            return;
        end
    end
end
end

function cl = find_complex_loops(L, serviceNodes, routerNodes, joinNodes)
% Service nodes in a strongly connected component with a router or a join.
cl = [];
if isempty(L)
    return;
end
ids = unique([L(:,1); L(:,2)])';
n = numel(ids);
[~, a] = ismember(L(:,1), ids);
[~, b] = ismember(L(:,2), ids);
R = false(n);
R(sub2ind([n n], a, b)) = true;
R = R | eye(n) > 0;
for k = 1:n
    R = R | (R(:,k) * R(k,:));
end
M = R & R';
done = false(1, n);
for i = 1:n
    if done(i)
        continue;
    end
    members = find(M(i,:));
    done(members) = true;
    if numel(members) > 1
        scc = ids(members);
        svc = scc(ismember(scc, serviceNodes));
        hasRouterOrJoin = any(ismember(scc, routerNodes) | ismember(scc, joinNodes));
        if ~isempty(svc) && hasRouterOrJoin
            cl = [cl, svc]; %#ok<AGROW>
        end
    end
end
end
