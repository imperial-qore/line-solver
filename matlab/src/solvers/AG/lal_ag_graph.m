function G = lal_ag_graph(agent, keep)
% G = LAL_AG_GRAPH(AGENT, KEEP) local transition graph of an agent record
%
% G(i,j) = 1 when some transition i -> j (i ~= j) with a positive value
% satisfies the predicate KEEP(transition).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
n = numel(agent.states);
G = zeros(n, n);
t = agent.transitions;
for k = 1:numel(t)
    if t(k).value > 0 && ~strcmp(t(k).source, t(k).target) && keep(t(k))
        G(strcmp(agent.states, t(k).source), strcmp(agent.states, t(k).target)) = 1;
    end
end
end
