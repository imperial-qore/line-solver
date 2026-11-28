function AvgTable = getCompositionAvgTable(self)
% AVGTABLE = GETCOMPOSITIONAVGTABLE(SELF)
% Marginal state table (Agent, State, Probability) of a finite LAL
% Composition, reached through getAvgTable; Properties.UserData carries the
% provenance (method, exact, truncated, fallback_reason, ...).
lal = lal_ag_ensure(self);
AvgTable = lal.stateTable;
end
