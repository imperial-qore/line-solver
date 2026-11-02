function varargout = getProbSysAggr(self,varargin)
% PN = GETPROBSYSSTATEAGGR()
% The result recorder captures the scalar this getter returned together
% with the solver that produced it -- see LineResultRecorder. Six of the
% statepr_* goldens hold exactly this number and nothing else, so recording
% it is what makes those goldens attributable instead of "the first bare
% number the example printed". The wrapper exists so that recording happens
% on EVERY exit path of the implementation below.
[scope, scopeGuard] = LineResultRecorder.enter(); %#ok<ASGLU>
[varargout{1:max(nargout,1)}] = getProbSysAggr_impl(self,varargin{:});
LineResultRecorder.captureScalar(scope, self, 'probSysAggr', varargout{1});
end

function Pn = getProbSysAggr_impl(self)
% GETPROBSYSAGGR_IMPL Implementation of GETPROBSYSAGGR; see the wrapper above.


[served, Pn] = LineBackend.serve(self, 'ncGetProbSysAggr');
if served
    return
end
% Normalizing constants are defined on CLOSED populations: an open class carried its infinite
% population into the recursion and failed with 'NaN and Inf not allowed', naming no requirement.
if any(isinf(self.model.getNumberOfJobs()))
    line_error('LINE:unsupported:OpenClass', mfilename, 'getProbSysAggr in SolverNC is defined on a CLOSED network; this model has an open class. Use SolverCTMC, SolverSSA or SolverLDES for state probabilities with open classes.');
end

if GlobalConstants.DummyMode
    Pn = NaN;
    return
end

T0 = tic;
% getStruct(true) syncs the node states into sn.state, as getProb does: the cached struct of a
% model never given an initial state carried empty blocks and failed in toMarginal.
sn = self.model.getStruct(true);
% now compute marginal probability
options = self.getOptions;
Solver.resetRandomGeneratorSeed(options.seed);
% solver_nc_jointaggr returns [Pr,G,lG,runtime]: lG is the THIRD output.
[Pn,~,lG] = solver_nc_jointaggr(sn, self.options);
self.result.('solver') = getName(self);
self.result.Prob.logNormConstAggr = lG;
self.result.Prob.joint = Pn;
runtime = toc(T0);
self.result.runtime = runtime;
end