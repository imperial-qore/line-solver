function varargout = getProbAggr(self,varargin)
% PROBAGGR = GETPROBAGGR(NODE, STATE)
%
% Probability of a SPECIFIC per-class job distribution at a station.
% Returns P(n1 jobs of class 1, n2 jobs of class 2, ...) for given state.
%
% Compare with getProbMarg: returns total queue-length distribution,
% i.e., P(n total jobs) summed over all class combinations.
%
% Input:
%   node  - Node object
%   state - Per-class job counts, e.g., [2,1] = 2 class-1, 1 class-2
%
% Output:
%   ProbAggr - Scalar probability in [0,1] (estimated via simulation)
% The result recorder captures the scalar this getter returned together
% with the solver that produced it -- see LineResultRecorder. Six of the
% statepr_* goldens hold exactly this number and nothing else, so recording
% it is what makes those goldens attributable instead of "the first bare
% number the example printed". The wrapper exists so that recording happens
% on EVERY exit path of the implementation below.
[scope, scopeGuard] = LineResultRecorder.enter(); %#ok<ASGLU>
[varargout{1:max(nargout,1)}] = getProbAggr_impl(self,varargin{:});
LineResultRecorder.captureScalar(scope, self, 'probAggr', varargout{1});
end

function ProbAggr = getProbAggr_impl(self, node, state)
% GETPROBAGGR_IMPL Implementation of GETPROBAGGR; see the wrapper above.
lal_ssa_refuse_states(self, 'getProbAggr');


% lang='cpp' answers from -a prob and lang='python' from the native solver's
% measured occupancy, both at the state the MODEL carries.
if nargin >= 3, args = {node, state}; else, args = {node}; end
[served, ProbAggr] = LineBackend.serve(self, 'ssaGetProbAggr', args{:});
if served
    return
end


if GlobalConstants.DummyMode
    ProbAggr = NaN;
    return
end

% we do not use probSysState as that is for joint states
TranSysStateAggr = self.sampleSysAggr;
sn = self.getStruct;
isf = sn.nodeToStateful(node.index);
TSS = cell2mat({TranSysStateAggr.t,TranSysStateAggr.state{isf}});
TSS(:,1)=[TSS(1,1);diff(TSS(:,1))];
if nargin<3 %~exist('state','var')
    state = sn.state{isf};
end
rows = findrows(TSS(:,2:end), state);
if ~isempty(rows)
    ProbAggr = sum(TSS(rows,1))/sum(TSS(:,1));
else
    line_warning(mfilename,'The state was not seen during the simulation.\n');
    ProbAggr = 0;
end
end