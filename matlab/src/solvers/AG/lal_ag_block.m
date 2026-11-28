function M = lal_ag_block(agent, action, role)
% M = LAL_AG_BLOCK(AGENT, ACTION, ROLE) local matrix of one endpoint
%
% Sum of the values of the transitions of the agent record AGENT with the
% given action label and role ('active' or 'passive'), indexed by the
% agent's local states.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
n = numel(agent.states);
M = zeros(n, n);
t = agent.transitions;
for k = 1:numel(t)
    if strcmp(t(k).role, role) && strcmp(t(k).action, action)
        i = find(strcmp(agent.states, t(k).source), 1);
        j = find(strcmp(agent.states, t(k).target), 1);
        M(i, j) = M(i, j) + t(k).value;
    end
end
end
