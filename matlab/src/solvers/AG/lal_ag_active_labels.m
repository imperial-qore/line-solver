function labels = lal_ag_active_labels(agent)
% LABELS = LAL_AG_ACTIVE_LABELS(AGENT) distinct active action labels of an
% agent record, in order of first appearance (Python dict.fromkeys order).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
labels = {};
t = agent.transitions;
for k = 1:numel(t)
    if strcmp(t(k).role, 'active') && ~any(strcmp(labels, t(k).action))
        labels{end+1} = t(k).action; %#ok<AGROW>
    end
end
end
