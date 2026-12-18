% Finds the response times along each path leading out of start until endNode
%
% P is the node-to-node routing of class r. The walk follows SIMPLE paths only,
% as findPathsCS does: a path that returns to a node it already holds is a
% routing loop, not a new branch. QN/TN gives the time of ONE visit, so each
% step is weighted by the mean number of visits per entry to that node inside
% the section (ModelAdapter_fjSectionVisits below): a station a loop of the
% section re-enters is charged all its visits. The visits are computed once,
% here, and the local walk hands them down; it recurses locally because the
% class declaration in ModelAdapter.m fixes the arity of the public method.
function ri = findPaths(sn, P, start, endNode, r, toMerge, QN, TN, currentTime, fjclassmap, fjforkmap, nonfjmodel)
    visits = [];
    if start ~= endNode
        visits = ModelAdapter_fjSectionVisits(P, start, endNode, size(P,1));
    end
    ri = findPathsWalk(sn, P, start, endNode, r, toMerge, QN, TN, currentTime, fjclassmap, fjforkmap, nonfjmodel, [], visits);
end

function ri = findPathsWalk(sn, P, start, endNode, r, toMerge, QN, TN, currentTime, fjclassmap, fjforkmap, nonfjmodel, visited, visits)
    if start == endNode
        % Add the current response time of the parallel branch to the list, but subtract the synchronisation time
        qLen = sum(QN(sn.nodeToStation(start), toMerge));
        tput = sum(TN(sn.nodeToStation(start), toMerge));
        ri = currentTime - qLen / tput;
        return
    end
    ri = [];
    if any(visited == start)
        return
    end
    visited(end+1) = start;
    for i=find(P(start, :))
        qLen = 0;
        tput = 1;
        if ~isnan(sn.nodeToStation(i))
            qLen = sum(QN(sn.nodeToStation(i), toMerge));
            tput = sum(TN(sn.nodeToStation(i), toMerge));
        end
        if sn.nodetype(i) == NodeType.Fork
            joinIdx = find(sn.fj(i,:));
            s = find(fjforkmap == i & fjclassmap == r);
            paths = findPathsWalk(sn, P, i, joinIdx, r, [toMerge,s], QN, TN, 0, fjclassmap, fjforkmap, nonfjmodel, visited, visits);
            lambdai = 1./paths;
            d0 = 0;
            parallel_branches = length(paths);
            for pow=0:(parallel_branches - 1)
                current_sum = sum(1./sum(nchoosek(lambdai, pow + 1),2));
                d0 = d0 + (-1)^pow * current_sum;
            end
            for cls=[toMerge,s]
                nonfjmodel.nodes{joinIdx}.setService(nonfjmodel.classes{cls}, Exp.fitMean(d0 - mean(paths)));
            end
            ri = [ri, findPathsWalk(sn, P, joinIdx, endNode, r, toMerge, QN, TN, currentTime + d0, fjclassmap, fjforkmap, nonfjmodel, visited, visits)];
        else
            % qLen/tput is the time of ONE visit; a station that a loop of the
            % section re-enters is visited visits(i) times per entry
            step = qLen/tput;
            if i ~= endNode
                step = step * visits(i);
            end
            ri = [ri, findPathsWalk(sn, P, i, endNode, r, toMerge, QN, TN, currentTime + step, fjclassmap, fjforkmap, nonfjmodel, visited, visits)];
        end
    end
end

function v = ModelAdapter_fjSectionVisits(P, startRow, endNode, orignodes)
% V = MODELADAPTER_FJSECTIONVISITS(P, STARTROW, ENDNODE, ORIGNODES)
% Mean number of visits per entry to each row of P inside the section P reaches
% from STARTROW without entering ENDNODE, which is absorbing in every class;
% rows are class-major, row = (class-1)*ORIGNODES+node. V(x) = N(x,x) of the
% section's fundamental matrix N = inv(I-Q): 1/(1-p) at a station with a
% self-loop of probability p. A row that no loop of the section re-enters, and
% every row outside the section, carries exactly 1, so a loop-free section is
% charged what it was before to the last bit.
n = size(P,1);
v = ones(1, n);
inside = false(1, n);
inside(startRow) = true;
todo = startRow;
while ~isempty(todo)
    x = todo(end); todo(end) = [];
    for y = find(P(x,:) > 0)
        if mod(y-1, orignodes)+1 == endNode || inside(y)
            continue
        end
        inside(y) = true;
        todo(end+1) = y; %#ok<AGROW>
    end
end
idx = find(inside);
Q = full(P(idx, idx));
m = numel(idx);
% rows on a cycle of the section: x reaches itself through Q
cyclic = false(1, m);
for a = 1:m
    seen = false(1, m);
    stack = find(Q(a,:) > 0);
    while ~isempty(stack)
        b = stack(end); stack(end) = [];
        if seen(b)
            continue
        end
        seen(b) = true;
        stack = [stack, find(Q(b,:) > 0)]; %#ok<AGROW>
    end
    cyclic(a) = seen(a);
end
if any(cyclic)
    Nf = inv(eye(m) - Q);
    d = diag(Nf)';
    v(idx(cyclic)) = d(cyclic);
end
end
