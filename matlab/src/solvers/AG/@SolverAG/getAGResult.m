function result = getAGResult(self)
% RESULT = GETAGRESULT(SELF)
% The result container, solving first if needed. For a finite LAL
% Composition it is the LAL result struct (stateTable, actionTable, method,
% exact, truncated, fallbackReason, diagnostics, ...); for a Network it is
% the ordinary solver result.
if isa(self.model, 'Composition')
    result = lal_ag_ensure(self);
    return
end
if ~self.hasResults()
    self.runAnalyzer();
end
result = self.result;
end
