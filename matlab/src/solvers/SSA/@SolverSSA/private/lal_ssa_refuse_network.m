function lal_ssa_refuse_network(self, caller)
% LAL_SSA_REFUSE_NETWORK(SELF, CALLER) refuse a queueing-network query
% (getTranAvg, getAvgChain, getAvgNode) on a LAL Composition with
% LINE:unsupported:Language. Such a getter reads chains, nodes or transient
% station metrics of a LINE Network, which a composition written in LAL does
% not have; its SSA reports the time-averaged state and action tables only.
% Mirrors the network-only refusals of native Python SolverSSA.
if isa(self.model, 'Composition')
    line_error('LINE:unsupported:Language', mfilename, ['%s requires a LINE Network model; SolverSSA on a ' ...
        'LAL composition reports the state and action tables (getAvgTable, getActTable).'], caller);
end
end
