function tranSysState = sampleSysAggr(self, numEvents, markActivePassive)
% TRANSYSSTATEAGGR = sampleSysAggr(NUMSAMPLES)


lal_ssa_refuse_path(self);
options = self.getOptions;
if strcmp(options.method,'mlmc')
    error('LINE:unsupported:Analysis','SSA MLMC estimates rewards; use getTranReward.');
end
if strcmp(options.method,'tstep')
    line_error('LINE:unsupported:Method', mfilename, 'SSA ''tstep'' returns steady-state averages only; it records no sample path.');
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
[served, tranSysState] = LineBackend.serve(self, 'ssaSampleSysAggr', numEvents);
if ~served
switch options.method
    case {'default','serial'}
        % the sample* contract (_kb/07): numEvents rows for every node, the
        % whole run's events, PHASE/DROP filled (ssa_sample_path)
        sn = self.getStruct;
        [t, blocks, ev] = ssa_sample_path(self, options, numEvents);
        for isf = 1:sn.nstateful
            [~, blocks{isf}] = State.toMarginal(sn, sn.statefulToNode(isf), blocks{isf});
        end
        tranSysState = struct();
        tranSysState.handle = self.model.getStatefulNodes';
        tranSysState.t = t;
        tranSysState.state = blocks;
        tranSysState.event = ev;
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
