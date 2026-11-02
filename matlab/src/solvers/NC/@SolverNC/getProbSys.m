function varargout = getProbSys(self,varargin)
% PN = GETPROBSYSSTATE()
% The result recorder captures the scalar this getter returned together
% with the solver that produced it -- see LineResultRecorder. Six of the
% statepr_* goldens hold exactly this number and nothing else, so recording
% it is what makes those goldens attributable instead of "the first bare
% number the example printed". The wrapper exists so that recording happens
% on EVERY exit path of the implementation below.
[scope, scopeGuard] = LineResultRecorder.enter(); %#ok<ASGLU>
[varargout{1:max(nargout,1)}] = getProbSys_impl(self,varargin{:});
LineResultRecorder.captureScalar(scope, self, 'probSys', varargout{1});
end

function Pn = getProbSys_impl(self)
% GETPROBSYS_IMPL Implementation of GETPROBSYS; see the wrapper above.


if GlobalConstants.DummyMode
    Pn = NaN;
    return
end

[served, Pn] = LineBackend.serve(self, 'ncGetProbSys');
if served
    return
end
% Normalizing constants are defined on CLOSED populations: an open class carried its infinite
% population into the recursion and failed with 'NaN and Inf not allowed', naming no requirement.
if any(isinf(self.model.getNumberOfJobs()))
    line_error('LINE:unsupported:OpenClass', mfilename, 'getProbSys in SolverNC is defined on a CLOSED network; this model has an open class. Use SolverCTMC, SolverSSA or SolverLDES for state probabilities with open classes.');
end

T0 = tic;
% getStruct(true) syncs the node states into sn.state, as getProb does: the cached struct of a
% model never given an initial state carried empty blocks and failed in toMarginal.
sn = self.model.getStruct(true);
% now compute marginal probability
options = self.getOptions;
Solver.resetRandomGeneratorSeed(options.seed);
% solver_nc_joint returns [Pr,G,lG,runtime]: lG is the THIRD output. Taking
% the second stored G into a field every other caller reads as a log, which
% corrupted any later getProb on the same solver object.
[Pn,~,lG] = solver_nc_joint(sn, self.options);
self.result.('solver') = getName(self);
self.result.Prob.logNormConstAggr = lG;
self.result.Prob.joint = Pn;
runtime = toc(T0);
self.result.runtime = runtime;
end