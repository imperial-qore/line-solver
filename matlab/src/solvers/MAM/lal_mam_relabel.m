function out = lal_mam_relabel(actionTable, mapping)
% OUT = LAL_MAM_RELABEL(ACTIONTABLE, MAPPING) present lowered action rows as node events
%
% MATLAB port of line_solver.lal.mam_lowering.relabel_action_table. MAPPING
% is the containers.Map 'agent.action' -> node-event label of a composition
% lowered by lal_mam_lower; rows are renamed through it and rows sharing a
% label are summed (the routes of one node event), in order of first
% appearance. Properties.UserData is kept.
if isempty(actionTable) || isempty(mapping) || mapping.Count == 0
    out = actionTable;
    return
end
labels = cellstr(string(actionTable.Action));
values = actionTable.Throughput;
order = {}; sums = [];
for k = 1:numel(labels)
    key = labels{k};
    if isKey(mapping, key)
        key = mapping(key);
    end
    m = find(strcmp(order, key), 1);
    if isempty(m)
        order{end+1, 1} = key; %#ok<AGROW>
        sums(end+1, 1) = values(k); %#ok<AGROW>
    else
        sums(m) = sums(m) + values(k);
    end
end
out = table(order, sums, 'VariableNames', {'Action', 'Throughput'});
out.Properties.UserData = actionTable.Properties.UserData;
end
