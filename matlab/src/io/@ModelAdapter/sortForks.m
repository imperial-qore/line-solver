function [forks, parents] = sortForks(sn, fjforkmap, fjclassmap, nonfjmodel)
forks = zeros(length(sn.nodetype), max(fjclassmap));
forks(find(sn.nodetype == NodeType.Fork), :) = 1;
parents = zeros(1, length(sn.nodetype));
parents(find(sn.nodetype == NodeType.Fork)) = find(sn.nodetype == NodeType.Fork);
for f=find(sn.nodetype == NodeType.Fork)'
    joinIdx = find(sn.fj(f,:));
    forkauxclasses = find(fjforkmap==f);
    for s=forkauxclasses(:)'
        r = fjclassmap(s);
        discovered_forks = zeros(length(sn.nodetype), 1);
        discovered_forks(find(sn.nodetype == NodeType.Fork)) = 1;
        nested = nestedForks(f, joinIdx, nonfjmodel.getLinkedRoutingMatrix{r,r}, discovered_forks, sn, false(length(sn.nodetype), 1));
        forks(:, r) = forks(:, r) & nested;
        parents(find(nested == 0)) = parents(f);
    end
end
end

function [nested, seen] = nestedForks(startNode, endNode, conn, forks, sn, seen)
nested = forks;
if startNode == endNode
    return;
end
% A branch may hold a routing loop (a self-loop, a retry), and the walk is a
% pure reachability question, so each node is expanded once: a second visit
% cannot clear a flag the first one left set.
if seen(startNode)
    return;
end
seen(startNode) = true;

for i=find(conn(startNode, :))
    if sn.nodetype(i) == NodeType.Fork
        forks(i) = 0;
    end
    [sub, seen] = nestedForks(i, endNode, conn, forks, sn, seen);
    forks = forks & sub;
end
nested = forks;
end