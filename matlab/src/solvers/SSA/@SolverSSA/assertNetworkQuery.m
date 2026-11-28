function assertNetworkQuery(self, caller)
% ASSERTNETWORKQUERY(SELF, CALLER) refuse getTranAvg, getAvgChain and
% getAvgNode on a LAL composition (LINE:unsupported:Language); the
% NetworkSolver hook they call first, since getAvgChain and getAvgNode are
% sealed.
lal_ssa_refuse_network(self, caller);
end
