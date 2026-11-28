function lal_ssa_refuse_states(self, caller)
% LAL_SSA_REFUSE_STATES(SELF, CALLER) refuse a per-station or system state
% probability on a LAL Composition. Such a getter reads the state set on the
% LINE stations (sn.stationToStateful, setState), which a composition does
% not have; mirrors SolverSSA._require_network_states in native Python.
if isa(self.model, 'Composition')
    line_error('LINE:unsupported:Metric', mfilename, ['%s requires network-specific state mappings; ' ...
        'use the LAL state table (getAvgTable) for a LAL composition.'], caller);
end
end
