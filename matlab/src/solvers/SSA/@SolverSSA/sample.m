function sampleNodeState = sample(self, node, numEvents, markActivePassive)
% TRANNODESTATE = SAMPLE(NODE, NUMSAMPLES, MARKACTIVEPASSIVE)
% Returns a sample path simulation trace showing state evolution at a node
%
% @brief Generates a stochastic simulation sample path with phase information at a node
%
% Runs a discrete-event stochastic simulation and records the sequence
% of states visited at a specified station along with timing information. The sample
% path includes detailed phase information from the service distributions, capturing
% all internal phases experienced during service.
%
% The SSA solver uses the Next Reaction Method (NRM) for efficient stochastic
% sampling when possible, or general serial CTMC simulation otherwise.
%
% @param self SolverSSA instance
% @param node Queue or node object (or node index as integer) to sample
% @param numEvents (optional) Number of events to simulate (default: solver's samples option)
%                    Use more samples for longer traces and better statistics.
% @param markActivePassive (optional) Boolean flag to distinguish active vs passive events
%                          - false (default): Mixed event list
%                          - true: Separate 'active' and 'passive' event arrays per time
%
% @return sampleNodeState Structure containing the sample path with fields:
%         - sampleNodeState.handle: Reference to the sampled node
%         - sampleNodeState.t: Vector of event times (increasing sequence)
%         - sampleNodeState.state: Matrix of states at event times
%           Shape: [num_events x (num_classes + phase_dimension)]
%         - sampleNodeState.event: Cell array of event information at each time
%         - sampleNodeState.isaggregate: Boolean false (phase-detailed sample)
%         - sampleNodeState.nodeIndex: Index of the sampled node
%         - sampleNodeState.numEvents: Number of events generated
%
% @note Phase information allows detailed analysis of service behavior including
%       time spent in each phase of phase-type distributions. For simpler class-only
%       analysis, use sampleAggr() instead.
%       Supported by CTMC and SSA solvers.
%
% @warning Simulation-based trace - results are stochastic and depend on random seed.
%          Set seed option in solver constructor for reproducibility:
%          solver = SolverSSA(model, 'seed', 12345);
%
% @see sampleAggr - Returns sample path aggregated over phases (simpler output)
% @see sample_sys - Returns system-wide sample path for all stations
%
% Example:
% @code
% model = Network('M_M_1');
% % ... model setup ...
% solver = SolverSSA(model, 'samples', 5000, 'seed', 54321);
% queue1 = model.nodes{1};
%
% % Generate sample path with 1000 events
% S = solver.sample(queue1, 1000);
%
% % Access and plot sample path
% times = S.t;
% states = S.state;
%
% % Plot number of jobs of class 1 vs time
% figure;
% plot(times, states(:,1));
% xlabel('Time');
% ylabel('Number of Jobs (Class 1)');
% title('Sample Path at Queue');
%
% % Mark active/passive events if needed
% S_marked = solver.sample(queue1, 1000, true);
% @endcode



if GlobalConstants.DummyMode
    sampleNodeState = NaN;
    return
end

options = self.getOptions;
if strcmp(options.method,'mlmc')
    error('LINE:MLMC:Getter','SSA MLMC estimates rewards; use getTranReward.');
end

if nargin<4
    markActivePassive = false;
end

if nargin>=3 %exist('numEvents','var')
    options.samples = numEvents;
else
    numEvents = options.samples;
end
% A backend that samples the trajectory itself (lang='cpp') answers here; the
% markActivePassive rearrangement below applies to its event cell unchanged.
[served, sampleNodeState] = LineBackend.serve(self, 'sample', node, numEvents);
if ~served
switch options.method
    case {'default','serial'}
        options.method = 'serial'; % nrm does not support tran*
        if ~isfield(options.config, 'warmupfrac') || isempty(options.config.warmupfrac)
            options.config.warmupfrac = 0; % a sample path keeps its initial transient (ssa_warmupfrac)
        end
        [tranSystemState, tranSync, startTag, preemptTag] = self.trajectory(options);
        event = tranSync;
        sn = self.getStruct;
        isf = sn.nodeToStateful(node.index);
        sampleNodeState = struct();
        sampleNodeState.handle = node;
        sampleNodeState.t = tranSystemState{1};
        sampleNodeState.state = tranSystemState{1+isf};
        
        sn = self.getStruct;
        % startTag/preemptTag: derived tags of each step, recorded by solver_ssa: sn.sync carries
        % none, so START and PREEMPT can only come from there.
        sampleNodeState.event = {};
        for e = 1:length(event)
            for a=1:length(sn.sync{event(e)}.active)
                sampleNodeState.event{end+1} = sn.sync{event(e)}.active{a};
                sampleNodeState.event{end}.t = sampleNodeState.t(e);
            end
            for p=1:length(sn.sync{event(e)}.passive)
                sampleNodeState.event{end+1} = sn.sync{event(e)}.passive{p};
                sampleNodeState.event{end}.t = sampleNodeState.t(e);
            end
            % PREEMPT before START at the same instant: the victim leaves the
            % server before the job that displaced it takes it.
            if e <= numel(preemptTag) && ~isempty(preemptTag{e})
                for j = 1:size(preemptTag{e},1)
                    sampleNodeState.event{end+1} = Event(EventType.PREEMPT, ...
                        sn.statefulToNode(preemptTag{e}(j,1)), preemptTag{e}(j,2));
                    sampleNodeState.event{end}.t = sampleNodeState.t(e);
                end
            end
            if e <= numel(startTag) && ~isempty(startTag{e})
                for j = 1:size(startTag{e},1)
                    sampleNodeState.event{end+1} = Event(EventType.START, ...
                        sn.statefulToNode(startTag{e}(j,1)), startTag{e}(j,2));
                    sampleNodeState.event{end}.t = sampleNodeState.t(e);
                end
            end
        end
        sampleNodeState.isaggregate = false;

    otherwise
        line_error('LINE:unsupported:Analysis', mfilename,'sample is not available in SolverSSA with the chosen method.');
end
end
%sampleNodeState.t = [0; sampleNodeState.t(2:end)];

if markActivePassive
    apevent = cell(1,length(sampleNodeState.t)-1);
    for ti = 1:length(apevent)
        % START and PREEMPT get their own fields: they are tags on the arc
        % that the active/passive pair already describes, so putting them in
        % either slot would displace the event that actually fired.
        apevent{ti} = struct('active',[],'passive',[],'start',{{}},'preempt',{{}});
    end
    for e=1:length(sampleNodeState.event)
        ti = find(sampleNodeState.event{e}.t == sampleNodeState.t);
        if ~isempty(ti) && ti<length(sampleNodeState.t)
        switch sampleNodeState.event{e}.event
            case EventType.ARV
                apevent{ti}.passive = sampleNodeState.event{e};
            case EventType.START
                apevent{ti}.start{end+1} = sampleNodeState.event{e};
            case EventType.PREEMPT
                apevent{ti}.preempt{end+1} = sampleNodeState.event{e};
            otherwise
                apevent{ti}.active = sampleNodeState.event{e};
        end
        end
    end
    sampleNodeState.event = apevent';
end

end
