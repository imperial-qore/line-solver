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

function probSysStateAggr = getProbSysAggr_impl(self)
% GETPROBSYSAGGR_IMPL Implementation of GETPROBSYSAGGR; see the wrapper above.
if GlobalConstants.DummyMode
    probSysStateAggr = NaN;
    return
end
% lang='cpp' answers from `-s jmt -a prob` and lang='java' from the JAR's own
% log-based estimator; see CppBackend/JavaBackend.jmtGetProbSysAggr.
[served, probSysStateAggr] = LineBackend.serve(self, 'jmtGetProbSysAggr');
if served
    return
end


sn = self.model.getStruct(true); % sync node states into sn.state
TranSysStateAggr = self.sampleSysAggr;
% sampleSysAggr holds one block per STATION, and a Source's block is a placeholder [Inf] with
% one row: concatenating it failed on every open model, so the Source stations are left out.
keep = find(sn.nodetype(sn.stationToNode) ~= NodeType.Source);
TSS = cell2mat([{TranSysStateAggr.t}, TranSysStateAggr.state(keep(:)')]);
TSS(:,1)=[diff(TSS(:,1));0];
state = sn.state;
nir = zeros(numel(keep),sn.nclasses);
for k=1:numel(keep)
    ist = keep(k);
    [~,nir(k,:)] = State.toMarginal(sn, sn.stationToNode(ist), state{sn.stationToStateful(ist)});
end
nir = nir';
rows = findrows(TSS(:,2:end), nir(:)');
if ~isempty(rows)
    probSysStateAggr = sum(TSS(rows,1))/sum(TSS(:,1));
else
    line_warning(mfilename,'The state was not seen during the simulation.\n');
    probSysStateAggr = 0;
end
end