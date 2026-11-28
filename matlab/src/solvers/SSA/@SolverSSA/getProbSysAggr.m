function varargout = getProbSysAggr(self,varargin)
% PROBSYSSTATEAGGR = GETPROBSYSSTATEAGGR()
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

function ProbSysAggr = getProbSysAggr_impl(self)
% GETPROBSYSAGGR_IMPL Implementation of GETPROBSYSAGGR; see the wrapper above.
lal_ssa_refuse_states(self, 'getProbSysAggr');


% lang='cpp' answers from -a prob and lang='python' from the native solver's
% measured occupancy.
[served, ProbSysAggr] = LineBackend.serve(self, 'ssaGetProbSysAggr');
if served
    return
end


if GlobalConstants.DummyMode
    ProbSysAggr = NaN;
    return
end

TranSysStateAggr = self.sampleSysAggr;
sn = self.model.getStruct(true); % sync node states into sn.state
% A Source's block holds one row against the trajectory's many: concatenating it failed on
% every open model, so the Source nodes are left out of both sides of the match.
keep = find(sn.nodetype(sn.statefulToNode) ~= NodeType.Source);
TSS = cell2mat([{TranSysStateAggr.t}, TranSysStateAggr.state(keep(:)')]);
TSS(:,1)=[TSS(1,1);diff(TSS(:,1))];
state = sn.state;
nir = zeros(numel(keep),sn.nclasses);
for k=1:numel(keep)
    isf = keep(k);
    ind = sn.statefulToNode(isf);
    if size(state{isf},1) > 1
        line_warning(mfilename,'Some states at node %d will be ignored. Please assign the node with a specific state.\n', ind);
    end
    [~,nir(k,:)] = State.toMarginal(sn, ind, state{isf}(1,:));
end
nir = nir';
rows = findrows(TSS(:,2:end), nir(:)');
if ~isempty(rows)
    ProbSysAggr = sum(TSS(rows,1))/sum(TSS(:,1));
else
    line_warning(mfilename,'The state was not seen during the simulation.\n');
    ProbSysAggr = 0;
end
end