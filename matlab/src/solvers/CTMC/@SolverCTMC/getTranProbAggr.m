function [Pi_t, SSnode_a] = getTranProbAggr(self, node)
% [PI_T, SSNODE_A] = GETTRANPROBSTATEAGGR(NODE)


[served, Pi_t, SSnode_a] = LineBackend.serve(self, 'ctmcGetTranProbAggr', node);
if served
    return
end

self.assertPhaseTypeStates('getTranProbAggr');

options = self.getOptions;
if isfield(options,'timespan')  && isfinite(options.timespan(2))
    sn = self.getStruct;
    % OUTPUT 11 IS THE AGGREGATE STATE SPACE. This read output 12, which is
    % EventFiltration -- a CELL of per-event matrices -- so the slice below
    % returned a 1x1 cell rather than the node's per-class counts, whatever the
    % model. See getTranProb.m for the analyzer's output list.
    [t,pi_t,~,~,~,~,~,~,~,~,SSa] = solver_ctmc_transient_analyzer(sn, options);
    % SSa is station-major (K columns per station, as QNt reads it), so a node index would
    % shift the slice whenever a non-station node precedes the station.
    ist = sn.nodeToStation(node.index);
    if isnan(ist)
        line_error('LINE:input:Argument', mfilename,'getTranProbAggr in SolverCTMC requires the input node to be a station.');
    end
    SSnode_a = SSa(:,(ist-1)*sn.nclasses+1:ist*sn.nclasses);
    Pi_t = [t, pi_t];
else
    line_error('LINE:input:Option', mfilename,'getTranProbAggr in SolverCTMC requires to specify a finite timespan T, e.g., SolverCTMC(model,''timespan'',[0,T]).');
end
end