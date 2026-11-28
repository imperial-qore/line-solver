function actionTable = getActTable(self)
% ACTIONTABLE = GETACTTABLE(SELF)
% Steady-state labelled event rates (Action, Throughput) of a finite LAL
% composition. Aliases: getActT, actT, getActionTable.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getActTable requires a finite LAL composition.');
end
lal = lal_ag_ensure(self);
actionTable = lal.actionTable;
end
