function stationStateAggr = sampleAggr(self, node, numEvents, markActivePassive)
% SAMPLE = SAMPLEAGGR(NODE, NUMSAMPLES)



lal_ssa_refuse_path(self);
if GlobalConstants.DummyMode
    stationStateAggr = NaN;
    return
end

if nargin<2 %~exist('node','var')
    line_error('LINE:input:Argument', mfilename,'sampleAggr requires to specify a station.');
end

if nargin<4
    markActivePassive = false;
end

%if exist('numsamples','var')
    %line_warning(mfilename,'SolveSSA does not support the numsamples parameter, use instead the samples option upon instantiating the solver.');
%end

% A backend that samples the trajectory itself (lang='cpp') answers here; the
% markActivePassive rearrangement below applies to its event cell unchanged.
if nargin >= 3, args = {node, numEvents}; else, args = {node}; end
[served, stationStateAggr] = LineBackend.serve(self, 'ssaSampleAggr', args{:});
if ~served
options = self.getOptions;
if strcmp(options.method,'mlmc')
    error('LINE:unsupported:Analysis','SSA MLMC estimates rewards; use getTranReward.');
end
if strcmp(options.method,'tstep')
    line_error('LINE:unsupported:Method', mfilename, 'SSA ''tstep'' returns steady-state averages only; it records no sample path.');
end
switch options.method
    case {'default','serial'}
        if nargin < 3
            numEvents = options.samples;
        end
        % the sample* contract (_kb/07): numEvents rows, the node's own events,
        % PHASE/DROP filled from the successor state (ssa_sample_path)
        sn = self.getStruct;
        isf = sn.nodeToStateful(node.index);
        [t, blocks, ev] = ssa_sample_path(self, options, numEvents);
        [~,nir] = State.toMarginal(sn, sn.statefulToNode(isf), blocks{isf});
        stationStateAggr = struct();
        stationStateAggr.handle = node;
        stationStateAggr.t = t;
        stationStateAggr.state = nir;
        stationStateAggr.event = ev(cellfun(@(e) e.node == node.index, ev));
        stationStateAggr.isaggregate = true;
    otherwise
        line_error('LINE:unsupported:Analysis', mfilename,'sampleAggr is not available in SolverSSA with the chosen method.');
end
end
%stationStateAggr.t = [0; stationStateAggr.t(2:end)];
if markActivePassive
    apevent = cell(1,length(stationStateAggr.t)-1);
    for ti = 1:length(apevent)
        apevent{ti} = struct('active',[],'passive',[]);
    end
    for e=1:length(stationStateAggr.event)
        ti = find(stationStateAggr.event{e}.t == stationStateAggr.t);
        if ~isempty(ti) && ti<length(stationStateAggr.t)
        switch stationStateAggr.event{e}.event
            case EventType.ARV
                apevent{ti}.passive = stationStateAggr.event{e};
            otherwise
                apevent{ti}.active = stationStateAggr.event{e};
        end
        end
    end
    stationStateAggr.event = apevent';
end
end
