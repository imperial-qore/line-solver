function tranSysState = sampleSysAggr(self, numEvents, markActivePassive)
% TRANSYSSTATEAGGR = sampleSysAggr(NUMSAMPLES)


options = self.getOptions;
if strcmp(options.method,'mlmc')
    error('LINE:MLMC:Getter','SSA MLMC estimates rewards; use getTranReward.');
end

if GlobalConstants.DummyMode
    tranSysState = NaN;
    return
end

if nargin<2 %~exist('numEvents','var')
    numEvents = options.samples;
end

if nargin<3
    markActivePassive = false;
end

% A backend that samples the trajectory itself (lang='cpp') answers here; the
% markActivePassive rearrangement below applies to its event cell unchanged.
[served, tranSysState] = LineBackend.serve(self, 'sampleSysAggr', numEvents);
if ~served
switch options.method
    case {'default','serial'}
        options.samples = numEvents;
        options.force = true;
        sn = self.getStruct;
        options.method = 'serial'; % nrm does not support tran*

        if ~isfield(options.config, 'warmupfrac') || isempty(options.config.warmupfrac)
            options.config.warmupfrac = 0; % a sample path keeps its initial transient (ssa_warmupfrac)
        end
        [tranSystemState, tranSync, startTag, preemptTag] = self.trajectory(options);
        tranSysState = struct();
        tranSysState.handle = self.model.getStatefulNodes';
        tranSysState.t = tranSystemState{1};
        tranSysState.state = {tranSystemState{2:end}};
        tranSysState.event = tranSync;
        event = tranSync;

        for isf=1:sn.nstateful
            if size(tranSysState.state{isf},1) > numEvents
                tranSysState.t = tranSystemState{1}(1:numEvents); % the time column, not the first cells
                tranSysState.state{isf} = tranSysState.state{isf}(1:numEvents,:);
            end
            [~,tranSysState.state{isf}] = State.toMarginal(sn,sn.statefulToNode(isf),tranSysState.state{isf});
        end

        sn = self.getStruct;
        % startTag/preemptTag: derived tags of each step (see solver_ssa), as sn.sync carries none
        tranSysState.event = {};
        for e = 1:length(event)
            for a=1:length(sn.sync{event(e)}.active)
                tranSysState.event{end+1} = sn.sync{event(e)}.active{a};
                tranSysState.event{end}.t = tranSysState.t(e);
            end
            for p=1:length(sn.sync{event(e)}.passive)
                tranSysState.event{end+1} = sn.sync{event(e)}.passive{p};
                tranSysState.event{end}.t = tranSysState.t(e);
            end
            % PREEMPT before START at the same instant: the victim leaves the
            % server before the job that displaced it takes it.
            if e <= numel(preemptTag) && ~isempty(preemptTag{e})
                for j = 1:size(preemptTag{e},1)
                    tranSysState.event{end+1} = Event(EventType.PREEMPT, ...
                        sn.statefulToNode(preemptTag{e}(j,1)), preemptTag{e}(j,2));
                    tranSysState.event{end}.t = tranSysState.t(e);
                end
            end
            if e <= numel(startTag) && ~isempty(startTag{e})
                for j = 1:size(startTag{e},1)
                    tranSysState.event{end+1} = Event(EventType.START, ...
                        sn.statefulToNode(startTag{e}(j,1)), startTag{e}(j,2));
                    tranSysState.event{end}.t = tranSysState.t(e);
                end
            end
        end
        tranSysState.isaggregate = true;
    otherwise
        line_error('LINE:unsupported:Analysis', mfilename,'sampleSys is not available in SolverSSA with the chosen method.');
end
end

if markActivePassive
    apevent = cell(1,length(tranSysState.t)-1);
    for ti = 1:length(apevent)
        % START/PREEMPT get their own fields, as in @SolverSSA/sample.m
        apevent{ti} = struct('active',[],'passive',[],'start',{{}},'preempt',{{}});
    end
    for e=1:length(tranSysState.event)
        ti = find(tranSysState.event{e}.t == tranSysState.t);
        if ~isempty(ti) && ti<length(tranSysState.t)
            switch tranSysState.event{e}.event
                case EventType.ARV
                    apevent{ti}.passive = tranSysState.event{e};
                case EventType.START
                    apevent{ti}.start{end+1} = tranSysState.event{e};
                case EventType.PREEMPT
                    apevent{ti}.preempt{end+1} = tranSysState.event{e};
                otherwise
                    apevent{ti}.active = tranSysState.event{e};
            end
        end
    end
    tranSysState.event = apevent';
end
end
