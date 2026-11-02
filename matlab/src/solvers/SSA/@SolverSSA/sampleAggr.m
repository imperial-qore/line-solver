function stationStateAggr = sampleAggr(self, node, numEvents, markActivePassive)
% SAMPLE = SAMPLEAGGR(NODE, NUMSAMPLES)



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
[served, stationStateAggr] = LineBackend.serve(self, 'sampleAggr', args{:});
if ~served
options = self.getOptions;
if strcmp(options.method,'mlmc')
    error('LINE:MLMC:Getter','SSA MLMC estimates rewards; use getTranReward.');
end
switch options.method
    case {'default','serial'}
        options.samples = numEvents;
        options.force = true;
        options.method = 'serial'; % nrm does not support tran*
        if ~isfield(options.config, 'warmupfrac') || isempty(options.config.warmupfrac)
            options.config.warmupfrac = 0; % a sample path keeps its initial transient (ssa_warmupfrac)
        end
        [tranSystemState, event] = self.trajectory(options);
        sn = self.getStruct;
        isf = sn.nodeToStateful(node.index);
        [~,nir]=State.toMarginal(sn,sn.statefulToNode(isf),tranSystemState{1+isf});
        stationStateAggr = struct();
        stationStateAggr.handle = node;
        stationStateAggr.t = tranSystemState{1};
        stationStateAggr.state = nir;
        sn = self.getStruct;
        stationStateAggr.event = {};
        for e = 1:length(event)
            for a=1:length(sn.sync{event(e)}.active)
                stationStateAggr.event{end+1} = sn.sync{event(e)}.active{a};
                stationStateAggr.event{end}.t = stationStateAggr.t(e);
            end
            for p=1:length(sn.sync{event(e)}.passive)
                stationStateAggr.event{end+1} = sn.sync{event(e)}.passive{p};
                stationStateAggr.event{end}.t = stationStateAggr.t(e);
            end
        end       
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
