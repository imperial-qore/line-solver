function AvgTable = getCompositionAvgTable(self)
% AVGTABLE = GETCOMPOSITIONAVGTABLE(SELF)
% Time-averaged marginal state table (Agent, State, Probability) of a LAL
% Composition, reached through getAvgTable; Properties.UserData carries the
% provenance (method, statistical, seed, events, duration, absorbed, ...).
lal = lal_ssa_ensure(self);
AvgTable = lal.stateTable;
end
