function v = lqn_act_visits(lqn)
% V = LQN_ACT_VISITS(LQN)
%
% Expected number of executions of every activity per invocation of its entry.
% The activity precedence arcs of a task are a transient Markov chain whose
% absorbing state is the reply, so the visit counts of the block solve
% v = e0*(I-P)^-1; a loop back-edge of weight 1-1/count returns count, and an
% AND-fork row summing above one returns the branching expectation, both of
% which are what a visit ratio means. Call arcs leave the block and drop out.
%
% V is an lqn.nidx-by-1 vector, nonzero only at activities. Shared by
% LQN_BALANCE_EQUATIONS and LQN_EXPORT_NLP, so both read the same visits.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

v = zeros(lqn.nidx, 1);
G = joinScaledGraph(lqn);
for t = 1:lqn.ntasks
    tidx = lqn.tshift + t;
    A = lqn.actsof{tidx};
    if isempty(A)
        continue
    end
    A = unique(A(:))';
    pos = zeros(lqn.nidx, 1);
    pos(A) = 1:numel(A);
    P = full(G(A, A));
    M = eye(numel(A)) - P;
    for eidx = lqn.entriesof{tidx}
        bound = find(G(eidx, :));
        bound = bound(ismember(bound, A));
        if isempty(bound)
            continue
        end
        e0 = zeros(1, numel(A));
        e0(pos(bound)) = 1;
        vv = e0 / M;
        v(A) = v(A) + reshape(vv, size(v(A)));
    end
end
end

% The precedence graph with the arcs into every AND-join target divided by the
% number of branches the join waits for.
%
% An AND-JOIN is the one place where flow does not add up: its target executes
% ONCE per fork, not once per branch, so summing the inbound arcs would count it
% as many times as there are branches. Dividing recovers the rate of one branch
% exactly when the branches carry equal rate, the case for a well-formed
% fork/join block. `actpretype` marks the joined PREDECESSORS, so a join target
% is any successor of one.
function G = joinScaledGraph(lqn)
G = lqn.graph;
if ~isfield(lqn, 'actpretype') || isempty(lqn.actpretype)
    return
end
pre = full(lqn.actpretype);
andpre = find(pre(:)' == ActivityPrecedenceType.PRE_AND);
if isempty(andpre)
    return
end
andpre = andpre(andpre <= size(G, 1));
for j = 1:size(G, 2)
    joined = andpre(G(andpre, j) ~= 0);
    if numel(joined) > 1
        G(joined, j) = G(joined, j) / numel(joined);
    end
end
end
