function [stateTable, actionTable] = lal_mam_tables(agentCol, stateCol, probCol, labels, tputs, prov)
% [STATETABLE, ACTIONTABLE] = LAL_MAM_TABLES(AGENTS, STATES, PROBS, LABELS, TPUTS, PROV)
% State table (Agent, State, Probability) and action table (Action,
% Throughput), both carrying the provenance struct PROV in
% Properties.UserData (fields method, exact, truncated, fallback_reason and
% any method-specific extras).
stateTable = table(reshape(agentCol, [], 1), reshape(stateCol, [], 1), reshape(double(probCol), [], 1), ...
    'VariableNames', {'Agent', 'State', 'Probability'});
actionTable = table(reshape(labels, [], 1), reshape(double(tputs), [], 1), ...
    'VariableNames', {'Action', 'Throughput'});
if ~isfield(prov, 'fallback_reason'), prov.fallback_reason = []; end
stateTable.Properties.UserData = prov;
actionTable.Properties.UserData = prov;
end
