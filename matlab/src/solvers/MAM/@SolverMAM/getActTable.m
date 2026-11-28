function actionTable = getActTable(self)
% ACTIONTABLE = GETACTTABLE(SELF)
% Labelled action throughputs (Action, Throughput) of a LAL composition.
% Aliases: getActT, actT, getActionTable.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getActTable requires a LAL composition.');
end
lal = lal_mam_ensure(self);
actionTable = lal.action_table;
end
