function stateSpaceAggr = getStateSpaceAggr(self)
% STATESPACEAGGR = GETSTATESPACEAGGR()

options = self.getOptions;

if self.isChainSolver()
    % Chain mode: no phases, so the aggregate space is the state space.
    stateSpaceAggr = self.getStateSpace();
    return
end

[served, stateSpaceAggr] = LineBackend.serve(self, 'ctmcGetStateSpaceAggr');
if served
    return
end

% The aggregate space is derivable from the model alone, exactly like the
% space in getStateSpace and the generator in getGenerator, so build it on
% demand rather than returning [] when nothing has been cached.
if options.force || isempty(self.result) || ~isfield(self.result,'spaceAggr')
    sn = self.getStruct;
    [InfGen,StateSpace,StateSpaceAggr,EventFiltration,~,~,sn] = solver_ctmc(sn, options);
    self.result.infGen = InfGen;
    self.result.space = StateSpace;
    self.result.spaceAggr = StateSpaceAggr;
    self.result.nodeSpace = sn.space;
    self.result.eventFilt = EventFiltration;
end
stateSpaceAggr = self.result.spaceAggr;
end