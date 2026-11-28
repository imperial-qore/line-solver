function actionTable = getActTable(self)
% ACTIONTABLE = GETACTTABLE(SELF)
% Estimated labelled action throughputs (Action, Throughput) of a LAL
% composition. Aliases: getActT, actT, getActionTable.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getActTable requires a LAL composition.');
end
lal = lal_ssa_ensure(self);
actionTable = lal.actionTable;
end
