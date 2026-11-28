function [Pi_t, SSsys] = getTranProbSys(self, t)
% [PI_T, SSSYS] = GETTRANPROBSYSSTATE()
% [PI_T, SSSYS] = GETTRANPROBSYS(T) on a LAL Composition: the joint state
% probabilities at time T from the composition initial distribution,
% pi0*expm(Q*T), and the joint state space. A discrete-time composition (an
% embedded MarkovChain) advances one step per unit of time: pi0*P^T with
% P = Q + I, for a nonnegative integer T.

if isa(self.model, 'Composition')
    if nargin < 2 || ~isscalar(t) || ~isfinite(t) || t < 0
        line_error('LINE:input:Argument', mfilename, 't must be finite and nonnegative.');
    end
    lal = lal_ctmc_ensure(self);
    if strcmp(lal.method, 'mdd')
        line_error('LINE:unsupported:Metric', mfilename, 'LAL MDD does not provide transient probabilities.');
    end
    if lal.discrete
        % a MarkovChain part: infGen is P - I, and t counts steps
        if abs(t - round(t)) > 1e-12
            line_error('LINE:input:Argument', mfilename, ['a discrete-time composition advances one step per ' ...
                'unit of time, so getTranProbSys requires a nonnegative integer number of steps.']);
        end
        P = lal.infGen + eye(size(lal.infGen, 1));
        Pi_t = lal.initialDistribution * (P ^ round(t));
    else
        Pi_t = lal.initialDistribution * expm(lal.infGen * t);
    end
    SSsys = lal.space;
    return
end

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