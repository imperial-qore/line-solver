function [Pi_t, SSsys] = getTranProbSys(self)
% [PI_T, SSSYS] = GETTRANPROBSYSSTATE()


[served, Pi_t, SSsys] = LineBackend.serve(self, 'ctmcGetTranProbSys');
if served
    return
end

if self.isChainSolver()
    % Chain mode: integrate (CTMC) or iterate (DTMC) from options.init_sol,
    % defaulting to the uniform distribution.
    options = self.getOptions;
    if ~isfield(options,'timespan') || ~isfinite(options.timespan(2))
        line_error('LINE:input:Option', mfilename,'getTranProbSys requires a finite timespan T, e.g., SolverCTMC(chain,''timespan'',[0,T]).');
    end
    [pi_t, t] = solver_ctmc_chain_transient(self.chainModel, options.init_sol, options.timespan);
    Pi_t = [t, pi_t];
    SSsys = self.getStateSpace();
    return
end

self.assertPhaseTypeStates('getTranProbSys');

options = self.getOptions;
if isfield(options,'timespan')  && isfinite(options.timespan(2))
    sn = self.getStruct;
    % Output 10 is StateSpace; 11 is StateSpaceAggr, which is what this used to
    % return under the name SSsys. See getTranProb.m for the analyzer's list.
    [t,pi_t,~,~,~,~,~,~,~,SSsys]  = solver_ctmc_transient_analyzer(sn, options);
    Pi_t = [t, pi_t];
else
    line_error('LINE:input:Option', mfilename,'getTranProbSys in SolverCTMC requires to specify a finite timespan T, e.g., SolverCTMC(model,''timespan'',[0,T]).');
end
end