function varargout = getProb(self,varargin)
% PNIR = GETPROB(NODE, STATE)
% The result recorder captures the scalar this getter returned together
% with the solver that produced it -- see LineResultRecorder. Six of the
% statepr_* goldens hold exactly this number and nothing else, so recording
% it is what makes those goldens attributable instead of "the first bare
% number the example printed". The wrapper exists so that recording happens
% on EVERY exit path of the implementation below.
[scope, scopeGuard] = LineResultRecorder.enter(); %#ok<ASGLU>
[varargout{1:max(nargout,1)}] = getProb_impl(self,varargin{:});
LineResultRecorder.captureScalar(scope, self, 'prob', varargout{1});
end

function Pnir = getProb_impl(self, node, state)
% GETPROB_IMPL Implementation of GETPROB; see the wrapper above.


if GlobalConstants.DummyMode
    Pnir = NaN;
    return
end

if nargin >= 3, args = {node, state}; else, args = {node}; end
[served, Pnir] = LineBackend.serve(self, 'ncGetProb', args{:});
if served
    return
end
% Normalizing constants are defined on CLOSED populations: an open class carried its infinite
% population into the recursion and failed with 'NaN and Inf not allowed', naming no requirement.
if any(isinf(self.model.getNumberOfJobs()))
    line_error('LINE:unsupported:OpenClass', mfilename, 'getProb in SolverNC is defined on a CLOSED network; this model has an open class. Use SolverCTMC, SolverSSA or SolverLDES for state probabilities with open classes.');
end

T0 = tic;
% sn was READ THREE LINES ABOVE its assignment, so getProb(node) without an
% explicit state threw "Unrecognized function or variable 'sn'" and only the
% two-argument call ever ran. Same defect the sampleAggr accessors carried.
% getStruct(true) syncs the node states into sn.state, as getProbAggr does: the
% cached struct answered for the state before the last setState.
sn = self.model.getStruct(true);
if nargin<3 %~exist('state','var')
    state = sn.state{sn.nodeToStateful(node.index)};
end
% now compute marginal probability
if isa(node,'Node')
    ist = sn.nodeToStation(node.index);
else
    ist = node;    
end
sn.state{ist} = state;

options = self.getOptions;
Solver.resetRandomGeneratorSeed(options.seed);

if ~isempty(self.result) && ~isempty(self.result.Prob) && isfield(self.result.Prob,'logNormConstAggr') && isfinite(self.result.Prob.logNormConstAggr)
    Pnir = solver_nc_marg(sn, self.options, self.result.Prob.logNormConstAggr);
else
    % the second output of solver_nc_marg is G, not log(G): caching it as the log made the
    % next getProbAggr on this solver normalize against the wrong constant
    [Pnir,G] = solver_nc_marg(sn, self.options);
    self.result.Prob.logNormConstAggr = log(G);
end
self.result.('solver') = getName(self);
self.result.Prob.marginal = Pnir;
runtime = toc(T0);
self.result.runtime = runtime;
% solver_nc_marg returns the LOG probability; getProb returns the probability, as SolverCTMC.getProb,
% SolverNC.getProbAggr/getProbSys and the C++ port do.
Pnir = exp(Pnir(ist));
end