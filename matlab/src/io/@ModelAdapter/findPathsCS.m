% Finds the response times along each path leading out of start until
% endNode taking into account class swithces
%
% The optional second output INNER lists the fork-join pairs NESTED on those
% paths, one row [forkNode, class, d0] per nested fork visited, where d0 is the
% order-statistic sojourn of the nested section, i.e. the time the path is
% charged for crossing it. fjFixedPoint reads it to report FJRespT of an inner
% pair.
%
% QN/TN gives the time of ONE visit and the walk follows simple paths only, so
% each step is weighted by the mean number of visits per entry to that
% (node,class) inside the section (ModelAdapter_fjSectionVisits below): a
% station a loop of the section re-enters is charged all its visits. The visits
% are computed once, here, and the local walk hands them down; it recurses
% locally because the class declaration in ModelAdapter.m fixes the arity of
% the public method.
function [ri, inner] = findPathsCS(sn, P, curNode, endNode, curClass, toMerge, QN, TN, currentTime, fjclassmap, fjforkmap, nonfjmodel, visited)
    if nargin < 13
        visited = [];
    end
    visits = [];
    if curNode ~= endNode
        % P is the linked routing matrix, one M x M block per class pair
        orignodes = size(P,1) / numel(nonfjmodel.classes);
        visits = ModelAdapter_fjSectionVisits(P, (curClass-1)*orignodes+curNode, endNode, orignodes);
    end
    [ri, inner] = findPathsCSWalk(sn, P, curNode, endNode, curClass, toMerge, QN, TN, currentTime, fjclassmap, fjforkmap, nonfjmodel, visited, visits);
end

function [ri, inner] = findPathsCSWalk(sn, P, curNode, endNode, curClass, toMerge, QN, TN, currentTime, fjclassmap, fjforkmap, nonfjmodel, visited, visits)
    inner = zeros(0,3);
    if curNode == endNode
        % Add the current response time of the parallel branch to the list, but subtract the synchronisation time
        qLen = sum(QN(sn.nodeToStation(curNode), toMerge));
        tput = sum(TN(sn.nodeToStation(curNode), toMerge));
        ri = currentTime - qLen / tput;
        return
    end
    ri = [];
    % P is the linked routing matrix, one M x M block per class pair, so M follows from its size. getStruct here
    % rebuilt the whole struct on every step, since the setService below invalidates it (_kb/11 gotchas)
    orignodes = size(P,1) / numel(nonfjmodel.classes);
    here = (curClass-1)*orignodes+curNode;
    % a path that returns to a (node,class) it already holds is a routing loop,
    % such as the .Aux self-loop of a call with mean above 1, not a new branch
    if any(visited == here)
        return
    end
    visited(end+1) = here;
    for transition=find(P(here, :))
        curMerge = toMerge;
        nextClass = floor((transition - 1) / orignodes) + 1;
        nextNode = transition-(nextClass-1) * orignodes; % new class
        curMerge(1) = nextClass;
        qLen = 0;
        tput = 1;
        if ~isnan(sn.nodeToStation(nextNode))
            qLen = sum(QN(sn.nodeToStation(nextNode), curMerge));
            tput = sum(TN(sn.nodeToStation(nextNode), curMerge));
        end
        if sn.nodetype(nextNode) == NodeType.Fork
            joinIdx = find(sn.fj(nextNode,:));
            s = find(fjforkmap == nextNode & fjclassmap == nextClass);
            [paths, innerSub] = findPathsCSWalk(sn, P, nextNode, joinIdx, nextClass, [curMerge,s], QN, TN, 0, fjclassmap, fjforkmap, nonfjmodel, visited, visits);
            % The inner join fires on the k-th branch completion, k = the branch
            % count on a standard join and the declared quorum on a PARTIAL one.
            kreq = sn_join_quorum(sn, joinIdx, nextClass, length(paths));
            d0 = fj_ordstat_exp(paths, kreq);
            for cls=[curMerge,s]
                nonfjmodel.nodes{joinIdx}.setService(nonfjmodel.classes{cls}, Exp.fitMean(max(d0 - mean(paths), 0)));
            end
            inner = [inner; innerSub; nextNode, nextClass, d0]; %#ok<AGROW>
            [riSub, innerSub] = findPathsCSWalk(sn, P, joinIdx, endNode, nextClass, curMerge, QN, TN, currentTime + d0, fjclassmap, fjforkmap, nonfjmodel, visited, visits);
            ri = [ri, riSub]; %#ok<AGROW>
            inner = [inner; innerSub]; %#ok<AGROW>
        else
            % qLen/tput is the time of ONE visit; a station that a loop of the
            % section re-enters is visited visits(transition) times per entry,
            % and the simple-path walk never follows that loop itself
            step = qLen/tput;
            if nextNode ~= endNode
                step = step * visits(transition);
            end
            [riSub, innerSub] = findPathsCSWalk(sn, P, nextNode, endNode, nextClass, curMerge, QN, TN, currentTime + step, fjclassmap, fjforkmap, nonfjmodel, visited, visits);
            ri = [ri, riSub]; %#ok<AGROW>
            inner = [inner; innerSub]; %#ok<AGROW>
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
