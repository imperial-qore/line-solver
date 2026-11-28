function partition = lal_grouped_partition(snapshot, groups, maxStates)
% PARTITION = LAL_GROUPED_PARTITION(SNAPSHOT, GROUPS, MAXSTATES)
%
% Validate a user partition of the agents into groups and complete it with
% singletons, without enumerating any state (port of
% lal_grouped.group_partition). GROUPS is a nonempty cell of nonempty
% cellstr; PARTITION is a cell of cellstr, the declared groups in order then
% one singleton per remaining agent in declaration order.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ~(isnumeric(maxStates) && isscalar(maxStates) && maxStates == round(maxStates) && maxStates > 0)
    line_error('LINE:input:Argument', mfilename, 'group_max_states must be a positive integer');
end
if ischar(groups) || isstring(groups) || ~iscell(groups) || isempty(groups)
    line_error('LINE:input:Argument', mfilename, 'groups must contain one or more lists of agent names');
end
names = {snapshot.agents.name};
seen = {};
partition = {};
for g = 1:numel(groups)
    group = groups{g};
    if isstring(group), group = cellstr(group); end
    if ischar(group) || ~iscell(group) || isempty(group) || ~all(cellfun(@ischar, group))
        line_error('LINE:input:Argument', mfilename, 'each group must be a nonempty list of agent names');
    end
    if ~all(ismember(group, names))
        line_error('LINE:input:Argument', mfilename, 'group contains an unknown agent');
    end
    if numel(unique(group)) ~= numel(group) || any(ismember(group, seen))
        line_error('LINE:input:Argument', mfilename, 'an agent may belong to only one group');
    end
    seen = [seen, reshape(group, 1, [])]; %#ok<AGROW>
    partition{end+1} = reshape(group, 1, []); %#ok<AGROW>
end
for k = 1:numel(names)
    if ~any(strcmp(seen, names{k}))
        partition{end+1} = names(k); %#ok<AGROW>
    end
end
end
