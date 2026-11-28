function actionTable = getActTable(self)
% ACTIONTABLE = GETACTTABLE(SELF)
% Labelled action throughputs (Action, Throughput) of a finite LAL
% composition, in the order of getEventLabels. Aliases: getActT, actT,
% getActionTable.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getActTable requires a LAL composition.');
end
lal = lal_ctmc_ensure(self);
if strcmp(lal.method, 'mdd')
    line_error('LINE:unsupported:Metric', mfilename, 'LAL MDD does not yet calculate action throughputs.');
end
actionTable = lal.actionTable;
end
