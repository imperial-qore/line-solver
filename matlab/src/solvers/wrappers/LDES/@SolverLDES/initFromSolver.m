function self = initFromSolver(self, initSolver)
% SELF = INITFROMSOLVER(INITSOLVER)
%
% Warm-start the simulation from the steady-state solution of an auxiliary
% solver.
%
% If the auxiliary solver is a SolverCTMC, the exact stationary distribution
% over the aggregate state space is computed and the initial state is set to
% the mode of that distribution (the most probable aggregate state). For any
% other network solver, the steady-state mean queue lengths are used instead
% and rounded to an integer placement that conserves each closed-class
% population (see NetworkSolver.warmStartPlacement).
%
% The placement is applied as the model initial state via initFromMarginal,
% as for every other state-driven solver, and LDES starts the run from it.
% Note that this modifies the initial state of the model object shared with
% any other solver instance.
%
% Since the simulation starts (approximately) in steady state, the transient
% removal filter is disabled (tranfilter = 'fixed' with warmupfrac = 0), so
% every simulated sample contributes to the estimators.
%
% Example:
% @code
% solver = SolverLDES(model, SolverMVA(model), 'samples', 50000);
% solver.getAvg();  % simulation starts from the MVA steady-state placement
% @endcode

sn = self.getStruct();   % SolverLDES.getStruct: the named uncapped-PAS refusal first
placement = NetworkSolver.warmStartPlacement(initSolver, sn);
self.model.initFromMarginal(placement);
self.options.config.tranfilter = 'fixed';
self.options.config.warmupfrac = 0;
end
