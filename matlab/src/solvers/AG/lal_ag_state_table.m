function T = lal_ag_state_table(agents, marginals)
% T = LAL_AG_STATE_TABLE(AGENTS, MARGINALS)
%
% Agent/State/Probability table of independent local marginals, one row per
% local state in declaration order (MARGINALS{k} is a row over the states of
% AGENTS(k)).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
names = {}; locals = {}; values = [];
for k = 1:numel(agents)
    for j = 1:numel(agents(k).states)
        names{end+1, 1} = agents(k).name; %#ok<AGROW>
        locals{end+1, 1} = agents(k).states{j}; %#ok<AGROW>
        values(end+1, 1) = double(marginals{k}(j)); %#ok<AGROW>
    end
end
T = table(names, locals, values, 'VariableNames', {'Agent', 'State', 'Probability'});
end
