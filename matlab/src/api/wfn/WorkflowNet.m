classdef WorkflowNet < Model
    % WorkflowNet - A Workflow Net (WF-net) model for performance analysis.
    %
    % A WF-net (van der Aalst, 1997/98) is a Petri net with exactly one source
    % place i (no incoming arcs), exactly one sink place o (no outgoing arcs),
    % and every place and transition on a directed path from i to o. A case is
    % one token put in i; it is complete when one token reaches o.
    %
    % WorkflowNet does not have a solver of its own. It checks that the net is
    % a WF-net and that it is sound, and then either analyses one case exactly
    % or compiles the net into an ordinary Network:
    %
    %   validate()            structural WF-net conditions
    %   checkSoundness(k)     k-soundness on the reachability graph
    %   getCycleTime()        exact phase-type law of the case duration of one
    %                         case without contention (any sound net, PH timing)
    %   getCycleTimeAnalysis()  moments, CDF, percentiles, expected firings per
    %                         transition and expected token-time per place
    %   getResourceLoads(lambda)  per-resource load of an open stream of cases
    %   toWorkflow()          equivalent Workflow, for block-structured nets
    %   toNetwork('forkjoin') fork-join queueing network, block-structured nets
    %   toNetwork('spn')      stochastic Petri net with a case-counter place,
    %                         any sound net
    %   getCaseMetrics(solver)  case throughput, WIP, cycle time and resource
    %                         utilisation from a solver of a compiled network
    %
    % TIMING. A timed transition fires after a phase-type delay (Exp, Erlang,
    % HyperExp, Coxian, Cox2, APH, PH) under race semantics with enabling
    % memory: a transition disabled by a conflicting firing loses its progress.
    % An immediate transition fires in zero time; among the enabled immediate
    % transitions only those of the highest priority fire, chosen with
    % probability proportional to their weights.
    %
    % SEMANTICS OF THE TWO NETWORK TARGETS WITH MANY CASES. The fork-join
    % target keeps case identity, since LINE joins only synchronise siblings of
    % the same job. The SPN target uses uncoloured tokens, so an AND-join may
    % pair tokens of different cases; its case-counter place gives the mean
    % number of cases in the system and, by Little's law, the exact mean cycle
    % time under that semantics. Percentiles are not available from it.
    %
    % Example:
    %   wfn = WorkflowNet('SimpleWFN');
    %   i  = wfn.addPlace('i');
    %   p  = wfn.addPlace('p');
    %   o  = wfn.addPlace('o');
    %   t1 = wfn.addTransition('Task1', Exp(1.0));
    %   t2 = wfn.addTransition('Task2', Exp(2.0));
    %   wfn.addArc(i, t1); wfn.addArc(t1, p);
    %   wfn.addArc(p, t2); wfn.addArc(t2, o);
    %   [isSound, report] = wfn.checkSoundness();
    %   ph = wfn.getCycleTime();          % hypoexponential, mean 1.5
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        places = {};           % Cell array of WFNPlace objects
        transitions = {};      % Cell array of WFNTransition objects
        arcs = {};             % Cell array of WFNArc objects
        sourcePlace;           % Source place i, set by validate() if not given
        sinkPlace;             % Sink place o, set by validate() if not given
        resources = {};        % Cell array of WFNResource objects
        arrivalProcess;        % Interarrival distribution of cases (open analysis), or []
        closedCases = 0;       % Number of concurrent cases (closed analysis), 0 = open
        stateCap = 1e5;        % Largest reachability graph explored before giving up
    end

    properties (Hidden)
        placeMap;              % Map from place name to index
        transitionMap;         % Map from transition name to index
        compiled;              % Element map of the last network built by toNetwork
    end

    properties (Constant, Hidden)
        % Names prefixed so that compiled networks never collide with user names.
        ReservedPrefix = 'wfn_';
    end

    methods
        function self = WorkflowNet(name)
            % WorkflowNet Create a new WorkflowNet instance
            %
            % SELF = WorkflowNet(NAME)

            self@Model(name);
            self.places = {};
            self.transitions = {};
            self.arcs = {};
            self.sourcePlace = [];
            self.sinkPlace = [];
            self.resources = {};
            self.arrivalProcess = [];
            self.closedCases = 0;
            self.placeMap = configureDictionary('string', 'double');
            self.transitionMap = configureDictionary('string', 'double');
            self.compiled = [];
        end

        function place = addPlace(self, name, initialMarking)
            % ADDPLACE Add a place to the workflow net
            %
            % PLACE = ADDPLACE(SELF, NAME, INITIALMARKING)
            %
            % INITIALMARKING is informational: the analyses always start
            % from k tokens in the source place, as WF-net soundness does.

            if nargin < 3
                initialMarking = 0;
            end
            name = char(name);
            self.checkNewName(name);
            place = WFNPlace(self, name, initialMarking);
            idx = length(self.places) + 1;
            self.places{idx} = place;
            place.index = idx;
            self.placeMap(name) = idx;
        end

        function transition = addTransition(self, name, distribution, timing, servers, priority, weight)
            % ADDTRANSITION Add a transition to the workflow net
            %
            % TRANSITION = ADDTRANSITION(SELF, NAME, DISTRIBUTION, TIMING, SERVERS, PRIORITY, WEIGHT)
            %
            % Parameters:
            %   name         - Transition name
            %   distribution - Firing-time distribution (default Exp(1)); an
            %                  Immediate distribution makes the transition immediate
            %   timing       - TimingStrategy.TIMED or TimingStrategy.IMMEDIATE
            %   servers      - Concurrent firings allowed (default Inf, i.e. no
            %                  contention unless a resource is assigned)
            %   priority     - Firing priority of an immediate transition (default 1)
            %   weight       - Firing weight of an immediate transition (default 1)

            if nargin < 3 || isempty(distribution)
                distribution = Exp(1);
            end
            if nargin < 4 || isempty(timing)
                if isa(distribution, 'Immediate')
                    timing = TimingStrategy.IMMEDIATE;
                else
                    timing = TimingStrategy.TIMED;
                end
            end
            if nargin < 5 || isempty(servers)
                servers = Inf;
            end
            if nargin < 6 || isempty(priority)
                priority = 1;
            end
            if nargin < 7 || isempty(weight)
                weight = 1;
            end
            if timing == TimingStrategy.IMMEDIATE
                distribution = Immediate.getInstance();
            elseif isa(distribution, 'Immediate')
                line_error('LINE:input:Argument', mfilename, ...
                    sprintf('Timed transition "%s" cannot have an Immediate distribution; declare it TimingStrategy.IMMEDIATE.', name));
            end
            if ~(servers >= 1)
                line_error('LINE:input:Argument', mfilename, 'Number of servers must be at least 1.');
            end
            if ~(weight > 0) || ~(priority > 0)
                line_error('LINE:input:Argument', mfilename, 'Firing weight and priority must be positive.');
            end
            name = char(name);
            self.checkNewName(name);
            transition = WFNTransition(self, name, distribution, timing, servers, priority, weight);
            idx = length(self.transitions) + 1;
            self.transitions{idx} = transition;
            transition.index = idx;
            self.transitionMap(name) = idx;
        end

        function arc = addArc(self, source, target, weight)
            % ADDARC Add an arc from a place to a transition or vice versa
            %
            % ARC = ADDARC(SELF, SOURCE, TARGET, WEIGHT)
            %
            % SOURCE and TARGET are WFNPlace/WFNTransition objects of this
            % net or their names; WEIGHT is a positive integer (default 1).

            if nargin < 4
                weight = 1;
            end
            if ischar(source) || isstring(source)
                source = self.getPlaceOrTransition(source);
            end
            if ischar(target) || isstring(target)
                target = self.getPlaceOrTransition(target);
            end
            self.checkOwned(source);
            self.checkOwned(target);
            if (isa(source, 'WFNPlace') && isa(target, 'WFNPlace')) || ...
                    (isa(source, 'WFNTransition') && isa(target, 'WFNTransition'))
                line_error('LINE:input:Model', mfilename, ...
                    'Arcs must connect a place to a transition or vice versa, not two places or two transitions.');
            end
            if ~(weight >= 1) || weight ~= round(weight)
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('Arc %s -> %s has weight %g; arc weights must be positive integers.', source.name, target.name, weight));
            end
            arc = WFNArc(self, source, target, weight);
            self.arcs{end+1} = arc;
        end

        function setSource(self, place)
            % SETSOURCE Declare the source place (checked by validate)

            if ischar(place) || isstring(place)
                place = self.getPlace(place);
            end
            if ~isa(place, 'WFNPlace')
                line_error('LINE:input:Model', mfilename, 'Source must be a WFNPlace object.');
            end
            self.checkOwned(place);
            self.sourcePlace = place;
        end

        function setSink(self, place)
            % SETSINK Declare the sink place (checked by validate)

            if ischar(place) || isstring(place)
                place = self.getPlace(place);
            end
            if ~isa(place, 'WFNPlace')
                line_error('LINE:input:Model', mfilename, 'Sink must be a WFNPlace object.');
            end
            self.checkOwned(place);
            self.sinkPlace = place;
        end

        function resource = setResource(self, transition, name, servers, scheduling)
            % SETRESOURCE Assign a shared resource to a timed transition
            %
            % RESOURCE = SETRESOURCE(SELF, TRANSITION, NAME, SERVERS, SCHEDULING)
            %
            % A resource is shared by every task that names it and by every
            % case. Calling it again with an existing NAME reuses that
            % resource; SERVERS and SCHEDULING, when given, update it.

            if ischar(transition) || isstring(transition)
                transition = self.getTransition(transition);
            end
            if ~isa(transition, 'WFNTransition')
                line_error('LINE:input:Argument', mfilename, 'First argument must be a transition.');
            end
            self.checkOwned(transition);
            if transition.timing == TimingStrategy.IMMEDIATE
                line_error('LINE:input:Argument', mfilename, ...
                    sprintf('Immediate transition "%s" takes no time and cannot hold a resource.', transition.name));
            end
            if isfinite(transition.servers)
                line_error('LINE:input:Argument', mfilename, ...
                    sprintf('Transition "%s" already limits its own concurrency to %d servers; a task is constrained either by its own servers or by a shared resource, not both.', ...
                    transition.name, transition.servers));
            end
            name = char(name);
            resource = [];
            for i = 1:length(self.resources)
                if strcmp(self.resources{i}.name, name)
                    resource = self.resources{i};
                    break;
                end
            end
            if isempty(resource)
                if nargin < 4 || isempty(servers)
                    servers = 1;
                end
                if nargin < 5 || isempty(scheduling)
                    scheduling = SchedStrategy.FCFS;
                end
                resource = WFNResource(name, servers, scheduling);
                self.resources{end+1} = resource;
            else
                if nargin >= 4 && ~isempty(servers)
                    resource.setServers(servers);
                end
                if nargin >= 5 && ~isempty(scheduling)
                    resource.setScheduling(scheduling);
                end
            end
            transition.resource = resource;
        end

        function setArrivalProcess(self, process, param)
            % SETARRIVALPROCESS Set the stream of cases for open analysis
            %
            % SETARRIVALPROCESS(SELF, 'poisson', RATE)
            % SETARRIVALPROCESS(SELF, 'map', MAPOBJ)
            % SETARRIVALPROCESS(SELF, DIST)     any interarrival distribution
            % SETARRIVALPROCESS(SELF, 'none')   clears it

            if isa(process, 'Distribution')
                self.arrivalProcess = process;
                return;
            end
            if nargin < 3
                param = [];
            end
            switch lower(char(process))
                case 'none'
                    self.arrivalProcess = [];
                case 'poisson'
                    if ~isnumeric(param) || ~isscalar(param) || ~(param > 0)
                        line_error('LINE:input:Argument', mfilename, 'A Poisson stream needs a positive rate.');
                    end
                    self.arrivalProcess = Exp(param);
                case 'map'
                    if ~isa(param, 'MarkovModulated')
                        line_error('LINE:input:Argument', mfilename, 'A MAP stream needs a MAP object.');
                    end
                    self.arrivalProcess = param;
                otherwise
                    line_error('LINE:input:Argument', mfilename, ...
                        sprintf('Unknown arrival process type: %s', char(process)));
            end
        end

        function setClosedCases(self, k)
            % SETCLOSEDCASES Set k concurrent cases (closed analysis); 0 = open

            if ~isnumeric(k) || ~isscalar(k) || k < 0 || k ~= round(k)
                line_error('LINE:input:Argument', mfilename, ...
                    'The number of closed cases must be a non-negative integer.');
            end
            self.closedCases = k;
        end

        function setStateCap(self, cap)
            % SETSTATECAP Set the largest state space explored by the analyses

            if ~isnumeric(cap) || ~isscalar(cap) || ~(cap >= 1)
                line_error('LINE:input:Argument', mfilename, 'The state cap must be a positive number.');
            end
            self.stateCap = cap;
        end

        function place = getPlace(self, name)
            % GETPLACE Get a place by name

            if isa(name, 'WFNPlace')
                place = name;
                return;
            end
            name = char(name);
            if ~isKey(self.placeMap, name)
                line_error('LINE:input:Model', mfilename, sprintf('Place "%s" not found.', name));
            end
            place = self.places{self.placeMap(name)};
        end

        function transition = getTransition(self, name)
            % GETTRANSITION Get a transition by name

            if isa(name, 'WFNTransition')
                transition = name;
                return;
            end
            name = char(name);
            if ~isKey(self.transitionMap, name)
                line_error('LINE:input:Model', mfilename, sprintf('Transition "%s" not found.', name));
            end
            transition = self.transitions{self.transitionMap(name)};
        end

        function [Pre, Post] = getIncidence(self)
            % GETINCIDENCE Input and output arc weights, places x transitions

            nP = length(self.places);
            nT = length(self.transitions);
            Pre = zeros(nP, nT);
            Post = zeros(nP, nT);
            for a = 1:length(self.arcs)
                arc = self.arcs{a};
                if isa(arc.source, 'WFNPlace')
                    Pre(arc.source.index, arc.target.index) = Pre(arc.source.index, arc.target.index) + arc.weight;
                else
                    Post(arc.target.index, arc.source.index) = Post(arc.target.index, arc.source.index) + arc.weight;
                end
            end
        end

        function validate(self)
            % VALIDATE Check the structural WF-net conditions
            %
            % VALIDATE(SELF) requires exactly one place without incoming arcs
            % (the source i), exactly one place without outgoing arcs (the
            % sink o), and every place and transition on a directed path from
            % i to o, which is strong connectivity once the arc o -> i is
            % added. A declared source or sink must be that place. On success
            % sourcePlace and sinkPlace are set; on failure a LINE:input:Model
            % error names the offending nodes.

            if isempty(self.places)
                line_error('LINE:input:Model', mfilename, 'A workflow net must have at least one place.');
            end
            if isempty(self.transitions)
                line_error('LINE:input:Model', mfilename, 'A workflow net must have at least one transition.');
            end
            [Pre, Post] = self.getIncidence();
            for t = 1:length(self.transitions)
                if ~any(Pre(:, t))
                    line_error('LINE:input:Model', mfilename, ...
                        sprintf('Transition "%s" has no input place, so it is not on a path from the source.', self.transitions{t}.name));
                end
                if ~any(Post(:, t))
                    line_error('LINE:input:Model', mfilename, ...
                        sprintf('Transition "%s" has no output place, so it is not on a path to the sink.', self.transitions{t}.name));
                end
            end
            srcCand = find(sum(Post, 2) == 0)';
            snkCand = find(sum(Pre, 2) == 0)';
            if numel(srcCand) ~= 1
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('A WF-net has exactly one source place (a place without incoming arcs); found %d: %s.', ...
                    numel(srcCand), self.nameList(self.places, srcCand)));
            end
            if numel(snkCand) ~= 1
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('A WF-net has exactly one sink place (a place without outgoing arcs); found %d: %s.', ...
                    numel(snkCand), self.nameList(self.places, snkCand)));
            end
            if ~isempty(self.sourcePlace) && self.sourcePlace.index ~= srcCand
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('Place "%s" was declared the source, but "%s" is the only place without incoming arcs.', ...
                    self.sourcePlace.name, self.places{srcCand}.name));
            end
            if ~isempty(self.sinkPlace) && self.sinkPlace.index ~= snkCand
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('Place "%s" was declared the sink, but "%s" is the only place without outgoing arcs.', ...
                    self.sinkPlace.name, self.places{snkCand}.name));
            end
            nP = length(self.places);
            nT = length(self.transitions);
            A = [zeros(nP), Pre > 0; (Post > 0)', zeros(nT)];
            fwd = WorkflowNet.bfs(A, srcCand);
            bwd = WorkflowNet.bfs(A', snkCand);
            off = find(~(fwd & bwd));
            if ~isempty(off)
                names = cell(1, numel(off));
                for j = 1:numel(off)
                    if off(j) <= nP
                        names{j} = self.places{off(j)}.name;
                    else
                        names{j} = self.transitions{off(j) - nP}.name;
                    end
                end
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('Not a WF-net: %s not on a path from source "%s" to sink "%s".', ...
                    strjoin(strcat('"', names, '"'), ', '), self.places{srcCand}.name, self.places{snkCand}.name));
            end
            self.sourcePlace = self.places{srcCand};
            self.sinkPlace = self.places{snkCand};
        end

        function [isSound, report] = checkSoundness(self, k, stateCap)
            % CHECKSOUNDNESS Decide k-soundness on the reachability graph
            %
            % [ISSOUND, REPORT] = CHECKSOUNDNESS(SELF, K, STATECAP)
            %
            % From the marking with K tokens in the source (default 1) the net
            % is k-sound when (1) the final marking, K tokens in the sink, is
            % reachable from every reachable marking (option to complete),
            % (2) no reachable marking puts K tokens in the sink together with
            % other tokens (proper completion) and (3) every transition fires
            % in some reachable marking (no dead transitions). The untimed net
            % is explored, as soundness is a property of the net, not of its
            % timing. A marking that strictly covers one of its ancestors
            % proves the net unbounded, hence unsound. If STATECAP markings
            % (default: the stateCap property) are explored first, the verdict
            % is 'unknown', never 'sound'.
            %
            % REPORT fields: k, verdict ('sound','unsound','unknown'),
            % stateSpaceSize, deadlocks, noOptionToComplete,
            % improperCompletion (cell arrays of markings, as row vectors over
            % places), deadTransitions (names), unbounded, unboundedWitness,
            % unboundedOrTooLarge, witnesses (readable one-line descriptions).

            if nargin < 2 || isempty(k)
                k = 1;
            end
            if nargin < 3 || isempty(stateCap)
                stateCap = self.stateCap;
            end
            if ~isnumeric(k) || ~isscalar(k) || k < 1 || k ~= round(k)
                line_error('LINE:input:Argument', mfilename, 'k must be a positive integer.');
            end
            self.validate();
            [Pre, Post] = self.getIncidence();
            nP = length(self.places);
            s = self.sourcePlace.index;
            o = self.sinkPlace.index;
            m0 = zeros(1, nP);
            m0(s) = k;
            mf = zeros(1, nP);
            mf(o) = k;

            report = struct();
            report.k = k;
            report.verdict = 'unknown';
            report.stateSpaceSize = 0;
            report.deadlocks = {};
            report.noOptionToComplete = {};
            report.improperCompletion = {};
            report.deadTransitions = {};
            report.unbounded = false;
            report.unboundedWitness = [];
            report.unboundedOrTooLarge = false;
            report.witnesses = {};

            [M, E, status, witness] = WorkflowNet.untimedReachability(Pre, Post - Pre, m0, stateCap);
            report.stateSpaceSize = size(M, 1);
            switch status
                case 'unbounded'
                    report.verdict = 'unsound';
                    report.unbounded = true;
                    report.unboundedWitness = witness(1, :);
                    report.witnesses{end+1} = sprintf('unbounded: %s strictly covers its ancestor %s', ...
                        self.markingString(witness(1, :)), self.markingString(witness(2, :)));
                    isSound = false;
                    return;
                case 'cap'
                    report.verdict = 'unknown';
                    report.unboundedOrTooLarge = true;
                    report.witnesses{end+1} = sprintf('state cap of %d markings reached before the reachability graph was complete', stateCap);
                    isSound = false;
                    return;
            end

            n = size(M, 1);
            isFinal = all(M == mf, 2);
            outdeg = zeros(n, 1);
            if ~isempty(E)
                outdeg = accumarray(E(:, 1), 1, [n 1]);
            end
            for i = find(outdeg == 0 & ~isFinal)'
                report.deadlocks{end+1} = M(i, :);
                report.witnesses{end+1} = sprintf('deadlock: %s enables no transition', self.markingString(M(i, :)));
            end
            for i = find(M(:, o) >= k & ~isFinal)'
                report.improperCompletion{end+1} = M(i, :);
                report.witnesses{end+1} = sprintf('improper completion: %s', self.markingString(M(i, :)));
            end
            coreach = false(n, 1);
            if any(isFinal)
                if isempty(E)
                    coreach = isFinal;
                else
                    Ar = sparse(E(:, 2), E(:, 1), true, n, n);
                    coreach = WorkflowNet.bfs(Ar, find(isFinal)')';
                end
            end
            for i = find(~coreach)'
                report.noOptionToComplete{end+1} = M(i, :);
                if outdeg(i) > 0
                    report.witnesses{end+1} = sprintf('no option to complete: from %s the final marking is unreachable', ...
                        self.markingString(M(i, :)));
                end
            end
            fired = false(1, length(self.transitions));
            if ~isempty(E)
                fired(unique(E(:, 3))) = true;
            end
            for t = find(~fired)
                report.deadTransitions{end+1} = self.transitions{t}.name;
                report.witnesses{end+1} = sprintf('dead transition: "%s" never fires', self.transitions{t}.name);
            end
            isSound = any(isFinal) && isempty(report.deadlocks) && isempty(report.improperCompletion) ...
                && isempty(report.noOptionToComplete) && isempty(report.deadTransitions);
            if isSound
                report.verdict = 'sound';
            else
                report.verdict = 'unsound';
            end
        end

        function ph = getCycleTime(self)
            % GETCYCLETIME Exact case cycle time of one case without contention
            %
            % PH = GETCYCLETIME(SELF)
            %
            % The reachability graph of the timed net from one token in the
            % source becomes an absorbing CTMC whose absorbing state is the
            % final marking; immediate transitions are folded out of it, so
            % the case duration is exactly phase-type for any sound net with
            % phase-type timing, series-parallel or not. Requires 1-soundness.

            an = self.getCycleTimeAnalysis();
            ph = an.ph;
        end

        function an = getCycleTimeAnalysis(self)
            % GETCYCLETIMEANALYSIS Full single-case analysis
            %
            % AN = GETCYCLETIMEANALYSIS(SELF) returns a struct with fields
            %   ph            - PH law of the case duration
            %   mean, variance, scv, moments (first three raw moments)
            %   cdf           - function handle t -> P(duration <= t)
            %   percentile    - function handle q in (0,1) -> q-quantile
            %   zeroTimeProb  - probability that a case completes in zero time
            %   firings       - table of expected firings per transition
            %   placeTime     - table of expected token-time per place
            %   numStates     - number of tangible transient states

            [alpha, Q, info] = self.singleCaseChain();
            n = size(Q, 1);
            if n == 0 || sum(alpha) <= GlobalConstants.FineTol
                line_error('LINE:unsupported:Structure', mfilename, ...
                    sprintf('Every case of "%s" completes in zero time, so its cycle time has no phase-type law.', self.name));
            end
            Nrow = (alpha / (-Q));
            m = zeros(1, 3);
            v = alpha;
            for j = 1:3
                v = v / (-Q);
                m(j) = factorial(j) * sum(v);
            end
            an = struct();
            an.ph = PH(alpha, Q);
            an.mean = m(1);
            an.moments = m;
            an.variance = m(2) - m(1)^2;
            an.scv = an.variance / m(1)^2;
            an.zeroTimeProb = 1 - sum(alpha);
            an.cdf = @(t) WorkflowNet.phCdf(alpha, Q, t);
            an.percentile = @(q) WorkflowNet.phQuantile(alpha, Q, q, m(1));
            firings = info.firings0 + Nrow * info.Rfire + Nrow * info.Gfire;
            tnames = cellfun(@(x) x.name, self.transitions, 'UniformOutput', false);
            pnames = cellfun(@(x) x.name, self.places, 'UniformOutput', false);
            an.firings = table(tnames(:), firings(:), 'VariableNames', {'Transition', 'ExpectedFirings'});
            an.placeTime = table(pnames(:), (Nrow * info.Mtang)', 'VariableNames', {'Place', 'ExpectedTokenTime'});
            an.numStates = n;
        end

        function loads = getResourceLoads(self, lambda)
            % GETRESOURCELOADS Per-resource load of an open stream of cases
            %
            % LOADS = GETRESOURCELOADS(SELF, LAMBDA) returns a table with one
            % row per resource and per task with a finite server count: the
            % offered load LAMBDA * sum_t E[firings of t] * E[time of t]
            % divided by the servers, using the expected firings of one case.
            % The open system is stable only if every load is below 1.
            % LAMBDA defaults to the rate of the arrival process.

            if nargin < 2 || isempty(lambda)
                if isempty(self.arrivalProcess)
                    line_error('LINE:input:Argument', mfilename, 'Give LAMBDA or set an arrival process.');
                end
                lambda = 1 / self.arrivalProcess.getMean();
            end
            an = self.getCycleTimeAnalysis();
            f = an.firings.ExpectedFirings;
            names = {};
            servers = [];
            demand = [];
            for r = 1:length(self.resources)
                res = self.resources{r};
                d = 0;
                for t = 1:length(self.transitions)
                    tr = self.transitions{t};
                    if ~isempty(tr.resource) && tr.resource == res
                        d = d + f(t) * tr.distribution.getMean();
                    end
                end
                names{end+1, 1} = res.name; %#ok<AGROW>
                servers(end+1, 1) = res.servers; %#ok<AGROW>
                demand(end+1, 1) = d; %#ok<AGROW>
            end
            for t = 1:length(self.transitions)
                tr = self.transitions{t};
                if tr.timing == TimingStrategy.TIMED && isfinite(tr.servers)
                    names{end+1, 1} = tr.name; %#ok<AGROW>
                    servers(end+1, 1) = tr.servers; %#ok<AGROW>
                    demand(end+1, 1) = f(t) * tr.distribution.getMean(); %#ok<AGROW>
                end
            end
            load = lambda * demand ./ servers;
            loads = table(names, servers, demand, load, load < 1, ...
                'VariableNames', {'Resource', 'Servers', 'DemandPerCase', 'Load', 'Stable'});
        end

        function tf = isBlockStructured(self)
            % ISBLOCKSTRUCTURED True if the net reduces to a process tree
            %
            % The net is reduced by five rules until nothing applies: fold a
            % single-input single-output transition between two places into
            % a place, fold a single-input single-output place between two
            % transitions into a transition, merge parallel places (AND
            % block), merge parallel transitions (XOR block, choices resolved
            % by immediate transitions of equal priority, in proportion to
            % their weights) and absorb a self-loop transition (geometric
            % loop). It is block-structured if it reduces to one place.

            self.validate();
            tf = self.reduceToTree();
        end

        function workflow = toWorkflow(self)
            % TOWORKFLOW Equivalent Workflow of a block-structured net
            %
            % WORKFLOW = TOWORKFLOW(SELF) maps each timed transition to an
            % activity with its distribution and each block to the Workflow
            % precedence of the same meaning. Immediate transitions take no
            % time and disappear; where a fork or join needs an anchor that
            % the net does not provide, an Immediate activity named
            % wfn_aux_<n> is added. Workflow.Loop executes its body a
            % geometric number of times >= 1, so a loop with work on its
            % return path is refused. Workflow models an Immediate activity
            % at rate GlobalConstants.Immediate, so its toPH() agrees with
            % getCycleTime() up to that rate, not to machine precision.

            self.requireSound(1);
            [ok, tree, reason] = self.reduceToTree();
            if ~ok
                line_error('LINE:unsupported:Structure', mfilename, ...
                    sprintf('toWorkflow requires a block-structured WF-net: %s', reason));
            end
            workflow = Workflow(sprintf('%s_workflow', self.name));
            st = struct('wf', workflow, 'naux', 0);
            [~, ~, st] = self.wfBranch(tree, st);
            for t = 1:length(self.transitions)
                if ~isempty(self.transitions{t}.workflowActivity) && ~isvalid(self.transitions{t}.workflowActivity)
                    self.transitions{t}.workflowActivity = [];
                end
            end
            workflow = st.wf;
        end

        function network = toNetwork(self, target, varargin)
            % TONETWORK Compile the workflow net to a LINE Network
            %
            % NETWORK = TONETWORK(SELF, TARGET, 'checkSoundness', TF)
            %
            % TARGET:
            %   'forkjoin' - block-structured nets. AND-split -> Fork, AND-join
            %                -> Join, XOR and loops -> probabilistic routing, a
            %                task -> Delay (no contention), a Queue of its own
            %                (finite servers) or the Queue of its resource.
            %                Tasks sharing a resource are told apart by class.
            %                Solvers: MVA (fork-join approximations), JMT, LDES.
            %   'spn'      - any sound net, as a stochastic Petri net with a
            %                case-counter place. A task on a resource becomes
            %                an immediate acquire followed by the timed task,
            %                which releases the resource; waiting tasks take a
            %                free server in random order, in proportion to
            %                their weights, whatever the resource scheduling
            %                (the fork-join target honours it). Its transitions
            %                create and destroy tokens (an AND-split makes two
            %                of one), which SolverSSA and SolverLDES simulate;
            %                SolverCTMC and SolverJMT do not support that.
            %
            % Open analysis (setArrivalProcess) gives a Source and a Sink;
            % closed analysis (setClosedCases(k)) recirculates k cases through
            % a zero-time restart. The soundness gate (k-soundness, k the
            % number of closed cases or 1) is on by default; pass
            % 'checkSoundness', false to skip it on nets too large to explore.

            if nargin < 2 || isempty(target)
                line_error('LINE:input:Argument', mfilename, 'Target must be specified as ''forkjoin'' or ''spn''.');
            end
            doCheck = true;
            for i = 1:2:numel(varargin)
                switch lower(varargin{i})
                    case 'checksoundness'
                        doCheck = logical(varargin{i+1});
                    otherwise
                        line_error('LINE:input:Argument', mfilename, sprintf('Unknown option "%s".', varargin{i}));
                end
            end
            if self.closedCases == 0 && isempty(self.arrivalProcess)
                line_error('LINE:input:Model', mfilename, ...
                    'Set an arrival process (open analysis) or setClosedCases(k) (closed analysis) before compiling to a Network.');
            end
            if self.closedCases > 0 && ~isempty(self.arrivalProcess)
                line_error('LINE:input:Model', mfilename, ...
                    'Both an arrival process and closed cases are set; clear one of them (setArrivalProcess(''none'') or setClosedCases(0)).');
            end
            self.validate();
            if doCheck
                self.requireSound(max(1, self.closedCases));
            end
            switch lower(target)
                case 'forkjoin'
                    network = self.compileToForkJoin();
                case 'spn'
                    network = self.compileToSPN();
                otherwise
                    line_error('LINE:input:Argument', mfilename, sprintf('Unknown compilation target: %s', target));
            end
        end

        function metrics = getCaseMetrics(self, solver)
            % GETCASEMETRICS Case-level metrics from a solver of a compiled net
            %
            % METRICS = GETCASEMETRICS(SELF, SOLVER), with SOLVER built on the
            % network returned by the last toNetwork call, returns a struct:
            %   target, mode    - 'forkjoin'/'spn', 'open'/'closed'
            %   throughput      - cases completed per unit time
            %   wip             - mean number of cases in the system
            %   cycleTime       - mean case cycle time (Little's law)
            %   resources       - table: resource, servers, utilisation
            %   tasks           - table: task, mean response time at its
            %                     station (forkjoin) or tokens in service (spn)
            %   places          - table of mean tokens per place (spn only)

            c = self.compiled;
            if isempty(c) || solver.model ~= c.network
                line_error('LINE:input:Argument', mfilename, ...
                    'The solver is not built on the network returned by the last toNetwork call of this WorkflowNet.');
            end
            [Q, U, R, T] = solver.getAvg();
            net = c.network;
            st = @(node) net.getStationIndex(node.name);
            metrics = struct('target', c.target, 'mode', c.mode);
            switch c.target
                case 'forkjoin'
                    if strcmp(c.mode, 'open')
                        X = c.lambda;
                        jidx = 0;
                        [metrics.cycleTime, ~] = WorkflowNet.fjTreeTime(c.tree, c, R, st, jidx);
                        metrics.wip = X * metrics.cycleTime;
                    else
                        X = T(st(c.restart), 1);
                        metrics.wip = c.k;
                        metrics.cycleTime = c.k / X;
                    end
                    metrics.throughput = X;
                    tnames = {};
                    tresp = [];
                    for j = 1:numel(c.tasks)
                        tnames{end+1, 1} = c.tasks(j).name; %#ok<AGROW>
                        tresp(end+1, 1) = R(st(c.tasks(j).node), c.tasks(j).class); %#ok<AGROW>
                    end
                    metrics.tasks = table(tnames, tresp, 'VariableNames', {'Task', 'RespT'});
                    rn = {};
                    rs = [];
                    ru = [];
                    for j = 1:numel(c.resources)
                        rn{end+1, 1} = c.resources(j).name; %#ok<AGROW>
                        rs(end+1, 1) = c.resources(j).servers; %#ok<AGROW>
                        ru(end+1, 1) = sum(U(st(c.resources(j).node), :)); %#ok<AGROW>
                    end
                    metrics.resources = table(rn, rs, ru, 'VariableNames', {'Resource', 'Servers', 'Utilization'});
                    metrics.places = table();
                case 'spn'
                    ci = st(c.counter);
                    metrics.wip = sum(Q(ci, :));
                    if strcmp(c.mode, 'open')
                        X = c.lambda;
                    else
                        X = sum(T(ci, :));
                    end
                    metrics.throughput = X;
                    metrics.cycleTime = metrics.wip / X;
                    pn = cell(numel(c.places), 1);
                    pq = zeros(numel(c.places), 1);
                    for j = 1:numel(c.places)
                        pn{j} = c.places{j}.name;
                        pq(j) = sum(Q(st(c.places{j}), :));
                    end
                    metrics.places = table(pn, pq, 'VariableNames', {'Place', 'QLen'});
                    tn = {};
                    tq = [];
                    for j = 1:numel(c.busy)
                        tn{end+1, 1} = c.busy(j).name; %#ok<AGROW>
                        tq(end+1, 1) = sum(Q(st(c.busy(j).place), :)); %#ok<AGROW>
                    end
                    metrics.tasks = table(tn, tq, 'VariableNames', {'Task', 'InService'});
                    rn = {};
                    rs = [];
                    ru = [];
                    for j = 1:numel(c.resources)
                        busy = 0;
                        for b = c.resources(j).busy
                            busy = busy + sum(Q(st(c.busy(b).place), :));
                        end
                        rn{end+1, 1} = c.resources(j).name; %#ok<AGROW>
                        rs(end+1, 1) = c.resources(j).servers; %#ok<AGROW>
                        ru(end+1, 1) = busy / c.resources(j).servers; %#ok<AGROW>
                    end
                    metrics.resources = table(rn, rs, ru, 'VariableNames', {'Resource', 'Servers', 'Utilization'});
            end
        end

        function savePNML(self, filename)
            % SAVEPNML Write the net to PNML with one token in the source
            %
            % SAVEPNML(SELF, FILENAME) builds the plain Petri net (no case
            % counter, no resources) and writes it with pnml_save, so that
            % WorkflowNet.fromPNML reads it back with its timing.

            self.validate();
            model = self.buildPlainNetwork(1);
            pnml_save(model, filename);
        end
    end

    methods (Hidden)
        function checkNewName(self, name)
            if isKey(self.placeMap, name) || isKey(self.transitionMap, name)
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('A place or transition named "%s" already exists in workflow net "%s".', name, self.name));
            end
            if strncmp(name, WorkflowNet.ReservedPrefix, numel(WorkflowNet.ReservedPrefix))
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('Names starting with "%s" are reserved for compiled networks: "%s".', WorkflowNet.ReservedPrefix, name));
            end
        end

        function checkOwned(self, obj)
            if isa(obj, 'WFNPlace')
                ok = obj.index >= 1 && obj.index <= numel(self.places) && self.places{obj.index} == obj;
            elseif isa(obj, 'WFNTransition')
                ok = obj.index >= 1 && obj.index <= numel(self.transitions) && self.transitions{obj.index} == obj;
            else
                ok = false;
            end
            if ~ok
                line_error('LINE:input:Model', mfilename, ...
                    sprintf('Element is not a place or transition of workflow net "%s".', self.name));
            end
        end

        function obj = getPlaceOrTransition(self, name)
            name = char(name);
            if isKey(self.placeMap, name)
                obj = self.places{self.placeMap(name)};
            elseif isKey(self.transitionMap, name)
                obj = self.transitions{self.transitionMap(name)};
            else
                line_error('LINE:input:Model', mfilename, sprintf('No place or transition named "%s" found.', name));
            end
        end

        function str = markingString(self, m)
            parts = {};
            for p = find(m)
                parts{end+1} = sprintf('%s:%d', self.places{p}.name, m(p)); %#ok<AGROW>
            end
            str = ['[', strjoin(parts, ', '), ']'];
        end

        function requireSound(self, k)
            [isSound, report] = self.checkSoundness(k);
            if strcmp(report.verdict, 'unknown')
                line_error('LINE:numerical:StateSpace', mfilename, ...
                    sprintf('Soundness of "%s" (k=%d) is undecided: %s. Raise stateCap, or skip the gate where the method allows it.', ...
                    self.name, k, WorkflowNet.formatReport(report)));
            end
            if ~isSound
                line_error('LINE:unsupported:Structure', mfilename, ...
                    sprintf('The WF-net "%s" is not %d-sound, so the case cycle time is undefined: %s', ...
                    self.name, k, WorkflowNet.formatReport(report)));
            end
        end

        function [alpha, Q, info] = singleCaseChain(self)
            % SINGLECASECHAIN Absorbing CTMC of one case, immediate states folded
            %
            % A state is the marking plus the phase of every enabled
            % phase-type transition with more than one phase. Zero-time
            % states (an immediate transition is enabled, or a newly enabled
            % transition still has to draw its initial phase) are eliminated
            % by solving for their absorption probabilities into tangible
            % states, and the expected immediate firings are carried along.

            self.requireSound(1);
            [Pre, Post] = self.getIncidence();
            C = Post - Pre;
            nP = length(self.places);
            nT = length(self.transitions);
            isImm = false(1, nT);
            prio = zeros(1, nT);
            wgt = zeros(1, nT);
            srv = zeros(1, nT);
            pha = cell(1, nT);
            phS = cell(1, nT);
            ord = zeros(1, nT);
            for t = 1:nT
                tr = self.transitions{t};
                isImm(t) = tr.timing == TimingStrategy.IMMEDIATE;
                prio(t) = tr.priority;
                wgt(t) = tr.weight;
                srv(t) = tr.servers;
                if ~isImm(t)
                    [pha{t}, phS{t}] = WorkflowNet.phRepresentation(tr.distribution, tr.name);
                    ord(t) = numel(pha{t});
                end
            end
            mf = zeros(1, nP);
            mf(self.sinkPlace.index) = 1;
            m0 = zeros(1, nP);
            m0(self.sourcePlace.index) = 1;

            keys = containers.Map('KeyType', 'char', 'ValueType', 'double');
            S = zeros(0, nP + nT);
            kind = zeros(0, 1);          % 1 = zero-time, 2 = tangible, 3 = absorbing
            ef = zeros(0, 1);
            et = zeros(0, 1);
            ev = zeros(0, 1);
            el = zeros(0, 1);
            S(1, :) = [m0, zeros(1, nT)];
            keys(sprintf('%d,', S(1, :))) = 1;
            head = 1;
            while head <= size(S, 1)
                x = S(head, :);
                m = x(1:nP);
                ph = x(nP+1:end);
                deg = WorkflowNet.enablingDegree(Pre, m);
                succ = zeros(0, nP + nT);
                val = zeros(0, 1);
                lab = zeros(0, 1);
                if all(m == mf)
                    kind(head, 1) = 3;
                elseif any(deg(isImm) > 0)
                    kind(head, 1) = 1;
                    en = find(isImm & deg > 0);
                    en = en(prio(en) == max(prio(en)));
                    for t = en
                        succ(end+1, :) = WorkflowNet.afterFiring(m, ph, C(:, t)', t, Pre, ord); %#ok<AGROW>
                        val(end+1, 1) = wgt(t) / sum(wgt(en)); %#ok<AGROW>
                        lab(end+1, 1) = t; %#ok<AGROW>
                    end
                else
                    act = min(deg, srv);
                    multi = find(~isImm & ord > 1 & act > 1, 1);
                    if ~isempty(multi)
                        line_error('LINE:unsupported:Distribution', mfilename, ...
                            sprintf(['Transition "%s" is enabled %d times at once with a %d-phase firing law; the exact ' ...
                            'single-case analysis keeps one phase per transition, so it supports concurrent firings ' ...
                            'only for exponential laws.'], self.transitions{multi}.name, act(multi), ord(multi)));
                    end
                    need = find(~isImm & ord > 1 & act > 0 & ph == 0, 1);
                    if ~isempty(need)
                        kind(head, 1) = 1;
                        for j = find(pha{need} > 0)
                            y = x;
                            y(nP + need) = j;
                            succ(end+1, :) = y; %#ok<AGROW>
                            val(end+1, 1) = pha{need}(j); %#ok<AGROW>
                            lab(end+1, 1) = 0; %#ok<AGROW>
                        end
                    else
                        kind(head, 1) = 2;
                        en = find(~isImm & act > 0);
                        if isempty(en)
                            line_error('LINE:internal:Invariant', mfilename, ...
                                sprintf('Sound net "%s" reached a dead marking %s in the timed chain.', self.name, self.markingString(m)));
                        end
                        for t = en
                            if ord(t) == 1
                                succ(end+1, :) = WorkflowNet.afterFiring(m, ph, C(:, t)', t, Pre, ord); %#ok<AGROW>
                                val(end+1, 1) = -phS{t} * act(t); %#ok<AGROW>
                                lab(end+1, 1) = t; %#ok<AGROW>
                            else
                                j = ph(t);
                                for j2 = find(phS{t}(j, :) > 0)
                                    if j2 ~= j
                                        y = x;
                                        y(nP + t) = j2;
                                        succ(end+1, :) = y; %#ok<AGROW>
                                        val(end+1, 1) = phS{t}(j, j2); %#ok<AGROW>
                                        lab(end+1, 1) = 0; %#ok<AGROW>
                                    end
                                end
                                exitRate = -sum(phS{t}(j, :));
                                if exitRate > GlobalConstants.FineTol
                                    succ(end+1, :) = WorkflowNet.afterFiring(m, ph, C(:, t)', t, Pre, ord); %#ok<AGROW>
                                    val(end+1, 1) = exitRate; %#ok<AGROW>
                                    lab(end+1, 1) = t; %#ok<AGROW>
                                end
                            end
                        end
                    end
                end
                for e = 1:size(succ, 1)
                    key = sprintf('%d,', succ(e, :));
                    if isKey(keys, key)
                        to = keys(key);
                    else
                        to = size(S, 1) + 1;
                        if to > self.stateCap
                            line_error('LINE:numerical:StateSpace', mfilename, ...
                                sprintf('The single-case chain of "%s" exceeds the state cap of %d states.', self.name, self.stateCap));
                        end
                        S(to, :) = succ(e, :);
                        keys(key) = to;
                    end
                    ef(end+1, 1) = head; %#ok<AGROW>
                    et(end+1, 1) = to; %#ok<AGROW>
                    ev(end+1, 1) = val(e); %#ok<AGROW>
                    el(end+1, 1) = lab(e); %#ok<AGROW>
                end
                head = head + 1;
            end

            n = size(S, 1);
            iZ = find(kind == 1);
            iT = find(kind == 2);
            iA = find(kind == 3);
            pos = zeros(n, 1);
            pos(iZ) = 1:numel(iZ);
            pos(iT) = 1:numel(iT);
            pos(iA) = 1:numel(iA);
            nZ = numel(iZ);
            nTT = numel(iT);
            fromZ = kind(ef) == 1;
            fromT = kind(ef) == 2;
            % zero-time part: probabilities
            PZZ = sparse(pos(ef(fromZ & kind(et) == 1)), pos(et(fromZ & kind(et) == 1)), ev(fromZ & kind(et) == 1), nZ, nZ);
            PZT = sparse(pos(ef(fromZ & kind(et) == 2)), pos(et(fromZ & kind(et) == 2)), ev(fromZ & kind(et) == 2), nZ, nTT);
            PZA = sparse(pos(ef(fromZ & kind(et) == 3)), ones(nnz(fromZ & kind(et) == 3), 1), ev(fromZ & kind(et) == 3), nZ, 1);
            lz = fromZ & el > 0;
            CZ = sparse(pos(ef(lz)), el(lz), ev(lz), nZ, nT);
            IZ = speye(nZ) - PZZ;
            BT = full(IZ \ PZT);
            BA = full(IZ \ PZA);
            FZ = full(IZ \ CZ);
            % tangible part: rates
            Q = zeros(nTT);
            Rfire = zeros(nTT, nT);
            Gfire = zeros(nTT, nT);
            for e = find(fromT)'
                s = pos(ef(e));
                r = ev(e);
                Q(s, s) = Q(s, s) - r;
                if el(e) > 0
                    Rfire(s, el(e)) = Rfire(s, el(e)) + r;
                end
                switch kind(et(e))
                    case 2
                        Q(s, pos(et(e))) = Q(s, pos(et(e))) + r;
                    case 1
                        z = pos(et(e));
                        Q(s, :) = Q(s, :) + r * BT(z, :);
                        Gfire(s, :) = Gfire(s, :) + r * FZ(z, :);
                end
            end
            info = struct();
            info.Rfire = Rfire;
            info.Gfire = Gfire;
            info.Mtang = S(iT, 1:nP);
            switch kind(1)
                case 2
                    alpha = zeros(1, nTT);
                    alpha(pos(1)) = 1;
                    info.firings0 = zeros(1, nT);
                case 1
                    alpha = BT(pos(1), :);
                    info.firings0 = FZ(pos(1), :);
                otherwise
                    alpha = zeros(1, 0);
                    info.firings0 = zeros(1, nT);
            end
            info.zeroTimeAbsorption = BA;
        end

        function [ok, tree, reason] = reduceToTree(self)
            % REDUCETOTREE Reduce a block-structured WF-net to a process tree
            %
            % Tree nodes are structs with field type in {'eps','task','seq',
            % 'and','xor','loop'}: 'task' carries the transition index t,
            % 'seq'/'and'/'xor' carry kids (cell), 'xor' carries probs and
            % 'loop' carries kids {do, redo} and the repeat probability q:
            % the case runs do, then with probability q runs redo and starts
            % over. Immediate transitions become 'eps'.

            [Pre, Post] = self.getIncidence();
            reason = '';
            tree = [];
            if any(Pre(:) > 1) || any(Post(:) > 1)
                ok = false;
                reason = 'an arc has weight greater than one';
                return;
            end
            pre = Pre > 0;
            post = Post > 0;
            nP = length(self.places);
            nT = length(self.transitions);
            aliveP = true(1, nP);
            aliveT = true(1, nT);
            src = self.sourcePlace.index;
            snk = self.sinkPlace.index;
            ptree = repmat({WorkflowNet.treeEps()}, 1, nP);
            ttree = cell(1, nT);
            headImm = false(1, nT);
            headW = zeros(1, nT);
            headPrio = zeros(1, nT);
            for t = 1:nT
                tr = self.transitions{t};
                if tr.timing == TimingStrategy.IMMEDIATE
                    ttree{t} = WorkflowNet.treeEps();
                    headImm(t) = true;
                else
                    ttree{t} = struct('type', 'task', 't', t, 'kids', {{}}, 'probs', [], 'q', 0);
                end
                headW(t) = tr.weight;
                headPrio(t) = tr.priority;
            end
            changed = true;
            while changed
                changed = false;
                % R1: fold transition t between p1 and p2 into place p1
                for t = find(aliveT)
                    ins = find(pre(:, t))';
                    outs = find(post(:, t))';
                    if numel(ins) == 1 && numel(outs) == 1 && ins ~= outs
                        p1 = ins;
                        p2 = outs;
                        if isequal(find(pre(p1, :)), t) && isequal(find(post(p2, :)), t)
                            ptree{p1} = WorkflowNet.treeSeq({ptree{p1}, ttree{t}, ptree{p2}});
                            pre(p1, :) = pre(p2, :);
                            pre(p2, :) = false;
                            post(p2, :) = false;
                            pre(:, t) = false;
                            post(:, t) = false;
                            aliveT(t) = false;
                            aliveP(p2) = false;
                            if p2 == snk
                                snk = p1;
                            end
                            changed = true;
                        end
                    end
                end
                % R2: fold place p between t1 and t2 into transition t1
                for p = find(aliveP)
                    if p == src || p == snk
                        continue;
                    end
                    prod = find(post(p, :));
                    cons = find(pre(p, :));
                    if numel(prod) == 1 && numel(cons) == 1 && prod ~= cons
                        t1 = prod;
                        t2 = cons;
                        if isequal(find(post(:, t1))', p) && isequal(find(pre(:, t2))', p)
                            ttree{t1} = WorkflowNet.treeSeq({ttree{t1}, ptree{p}, ttree{t2}});
                            post(:, t1) = post(:, t2);
                            pre(:, t2) = false;
                            post(:, t2) = false;
                            pre(p, :) = false;
                            post(p, :) = false;
                            aliveT(t2) = false;
                            aliveP(p) = false;
                            changed = true;
                        end
                    end
                end
                % R3: AND block, parallel places with the same single producer and consumer
                ap = find(aliveP);
                for a = ap
                    if ~aliveP(a) || a == src || a == snk
                        continue;
                    end
                    pa = find(post(a, :));
                    ca = find(pre(a, :));
                    if numel(pa) ~= 1 || numel(ca) ~= 1
                        continue;
                    end
                    for b = ap(ap > a)
                        if ~aliveP(b) || b == src || b == snk
                            continue;
                        end
                        if isequal(find(post(b, :)), pa) && isequal(find(pre(b, :)), ca)
                            ptree{a} = WorkflowNet.treeAnd({ptree{a}, ptree{b}});
                            pre(b, :) = false;
                            post(b, :) = false;
                            aliveP(b) = false;
                            changed = true;
                        end
                    end
                end
                % R4: XOR block, parallel transitions with the same single input and output
                at = find(aliveT);
                for a = at
                    if ~aliveT(a)
                        continue;
                    end
                    ia = find(pre(:, a))';
                    oa = find(post(:, a))';
                    if numel(ia) ~= 1 || numel(oa) ~= 1
                        continue;
                    end
                    for b = at(at > a)
                        if ~aliveT(b)
                            continue;
                        end
                        if isequal(find(pre(:, b))', ia) && isequal(find(post(:, b))', oa)
                            comp = find(pre(ia, :));
                            [okc, why] = WorkflowNet.choiceResolvable(comp, headImm, headPrio, self.places{ia}.name);
                            if ~okc
                                reason = why;
                                continue;
                            end
                            wa = headW(a);
                            wb = headW(b);
                            ttree{a} = WorkflowNet.treeXor({ttree{a}, ttree{b}}, [wa, wb] / (wa + wb));
                            headW(a) = wa + wb;
                            pre(:, b) = false;
                            post(:, b) = false;
                            aliveT(b) = false;
                            changed = true;
                        end
                    end
                end
                % R5: loop, a transition whose only input and only output is p
                for t = find(aliveT)
                    ins = find(pre(:, t))';
                    outs = find(post(:, t))';
                    if numel(ins) == 1 && isequal(ins, outs)
                        p = ins;
                        comp = find(pre(p, :));
                        if numel(comp) < 2
                            continue;
                        end
                        [okc, why] = WorkflowNet.choiceResolvable(comp, headImm, headPrio, self.places{p}.name);
                        if ~okc
                            reason = why;
                            continue;
                        end
                        q = headW(t) / sum(headW(comp));
                        ptree{p} = WorkflowNet.treeLoop(ptree{p}, ttree{t}, q);
                        pre(:, t) = false;
                        post(:, t) = false;
                        aliveT(t) = false;
                        changed = true;
                    end
                end
            end
            ok = ~any(aliveT) && nnz(aliveP) == 1;
            if ok
                tree = ptree{find(aliveP, 1)};
            elseif isempty(reason)
                left = find(aliveT);
                reason = sprintf('the reduction to series, AND, XOR and loop blocks stops with transitions %s left, so the net is not block-structured', ...
                    self.nameList(self.transitions, left));
            end
        end

        function [h, tl, st] = wfBranch(self, node, st)
            % WFBRANCH Emit NODE as a self-contained fragment, return its head and tail activities

            switch node.type
                case 'task'
                    [h, st] = self.wfTask(node.t, st);
                    tl = h;
                case 'seq'
                    kids = node.kids;
                    if strcmp(kids{1}.type, 'task')
                        [h, st] = self.wfTask(kids{1}.t, st);
                        kids(1) = [];
                    else
                        [h, st] = WorkflowNet.wfAux(st);
                    end
                    if ~isempty(kids) && strcmp(kids{end}.type, 'task')
                        [tl, st] = self.wfTask(kids{end}.t, st);
                        kids(end) = [];
                    elseif isempty(kids)
                        tl = h;
                    else
                        [tl, st] = WorkflowNet.wfAux(st);
                    end
                    if ~strcmp(h, tl)
                        st = self.wfEmit(WorkflowNet.treeSeq(kids), h, tl, st);
                    end
                case 'eps'
                    [h, st] = WorkflowNet.wfAux(st);
                    tl = h;
                otherwise
                    [h, st] = WorkflowNet.wfAux(st);
                    [tl, st] = WorkflowNet.wfAux(st);
                    st = self.wfEmit(node, h, tl, st);
            end
        end

        function st = wfEmit(self, node, pre, post, st)
            % WFEMIT Emit precedences leading from activity PRE through NODE to activity POST

            switch node.type
                case 'eps'
                    st.wf.addPrecedence(Workflow.Serial(pre, post));
                case 'task'
                    [a, st] = self.wfTask(node.t, st);
                    st.wf.addPrecedence(Workflow.Serial(pre, a, post));
                case 'seq'
                    kids = node.kids;
                    cur = pre;
                    i = 1;
                    while i <= numel(kids)
                        k = kids{i};
                        if strcmp(k.type, 'task')
                            [a, st] = self.wfTask(k.t, st);
                            st.wf.addPrecedence(Workflow.Serial(cur, a));
                            cur = a;
                            i = i + 1;
                        else
                            if i < numel(kids) && strcmp(kids{i+1}.type, 'task')
                                [nxt, st] = self.wfTask(kids{i+1}.t, st);
                                step = 2;
                            elseif i == numel(kids)
                                nxt = post;
                                step = 1;
                            else
                                [nxt, st] = WorkflowNet.wfAux(st);
                                step = 1;
                            end
                            st = self.wfEmit(k, cur, nxt, st);
                            cur = nxt;
                            i = i + step;
                        end
                    end
                    if ~strcmp(cur, post)
                        st.wf.addPrecedence(Workflow.Serial(cur, post));
                    end
                case {'and', 'xor'}
                    heads = cell(1, numel(node.kids));
                    tails = cell(1, numel(node.kids));
                    for j = 1:numel(node.kids)
                        [heads{j}, tails{j}, st] = self.wfBranch(node.kids{j}, st);
                    end
                    if strcmp(node.type, 'and')
                        st.wf.addPrecedence(Workflow.AndFork(pre, heads));
                        st.wf.addPrecedence(Workflow.AndJoin(tails, post));
                    else
                        st.wf.addPrecedence(Workflow.OrFork(pre, heads, node.probs));
                        st.wf.addPrecedence(Workflow.OrJoin(tails, post));
                    end
                case 'loop'
                    if ~strcmp(node.kids{2}.type, 'eps')
                        line_error('LINE:unsupported:Structure', mfilename, ...
                            ['toWorkflow cannot express a loop with work on its return path: Workflow.Loop repeats a ' ...
                            'single body a geometric number of times. getCycleTime and toNetwork handle this net.']);
                    end
                    [h, ~, st] = self.wfBranch(node.kids{1}, st);
                    st.wf.addPrecedence(Workflow.Loop(pre, {h, post}, 1 / (1 - node.q)));
            end
        end

        function [name, st] = wfTask(self, t, st)
            tr = self.transitions{t};
            name = tr.name;
            if ~isKey(st.wf.activityMap, name)
                tr.workflowActivity = st.wf.addActivity(name, tr.distribution);
            end
        end

        function network = compileToForkJoin(self)
            % COMPILETOFORKJOIN Fork-join queueing network of a block-structured net

            [ok, tree, reason] = self.reduceToTree();
            if ~ok
                line_error('LINE:unsupported:Structure', mfilename, ...
                    sprintf('toNetwork(''forkjoin'') requires a block-structured WF-net: %s. Use toNetwork(''spn'').', reason));
            end
            closed = self.closedCases > 0;
            network = Network(sprintf('%s_forkjoin', self.name));
            % tasks on a resource shared with another task need their own class
            nT = length(self.transitions);
            useCount = zeros(1, length(self.resources));
            for t = 1:nT
                r = self.resourceIndex(self.transitions{t});
                if r > 0
                    useCount(r) = useCount(r) + 1;
                end
            end
            g = struct('kind', {}, 'node', {}, 'cls', {}, 'name', {});
            g(1).kind = 'endpoint';
            if closed
                g(1).node = Delay(network, [WorkflowNet.ReservedPrefix 'restart']);
            else
                g(1).node = Source(network, [WorkflowNet.ReservedPrefix 'source']);
                g(2).kind = 'sink';
                g(2).node = Sink(network, [WorkflowNet.ReservedPrefix 'sink']);
            end
            fj = struct('g', g, 'E', zeros(0, 4), 'nfork', 0, 'taskVertex', zeros(1, nT), ...
                'resNode', {cell(1, length(self.resources))}, 'taskNode', {cell(1, nT)}, 'joins', {{}});
            % vertex classes are filled in after the classes exist; cls holds a task index (0 = case class)
            [vin, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
            if closed
                [vout, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                fj.E(end+1, :) = [1, vin, 1, 0];
                fj.E(end+1, :) = [vout, 1, 1, 0];
            else
                [vout, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                fj.E(end+1, :) = [1, vin, 1, 0];
                fj.E(end+1, :) = [vout, 2, 1, 0];
            end
            fj = self.fjEmit(tree, vin, vout, fj, network, useCount);
            [fj, dist] = WorkflowNet.fjResolve(fj, network);
            % classes
            if closed
                caseClass = ClosedClass(network, 'Case', self.closedCases, fj.g(1).node, 0);
            else
                caseClass = OpenClass(network, 'Case', 0);
            end
            classes = {caseClass};
            clsOf = zeros(1, nT);
            for t = 1:nT
                r = self.resourceIndex(self.transitions{t});
                if r > 0 && useCount(r) > 1
                    if closed
                        classes{end+1} = ClosedClass(network, ['Case_' self.transitions{t}.name], 0, fj.g(1).node, 0); %#ok<AGROW>
                    else
                        classes{end+1} = OpenClass(network, ['Case_' self.transitions{t}.name], 0); %#ok<AGROW>
                    end
                    clsOf(t) = numel(classes);
                else
                    clsOf(t) = 1;
                end
            end
            vcls = ones(1, numel(fj.g));
            for v = 1:numel(fj.g)
                if fj.g(v).cls > 0
                    vcls(v) = clsOf(fj.g(v).cls);
                end
            end
            % service
            if closed
                fj.g(1).node.setService(caseClass, Immediate.getInstance());
            else
                fj.g(1).node.setArrival(caseClass, self.arrivalProcess);
            end
            tasks = struct('name', {}, 'node', {}, 'class', {});
            for t = 1:nT
                if fj.taskVertex(t) > 0
                    tr = self.transitions{t};
                    nd = fj.g(fj.taskVertex(t)).node;
                    nd.setService(classes{clsOf(t)}, tr.distribution);
                    tasks(end+1) = struct('name', tr.name, 'node', nd, 'class', clsOf(t)); %#ok<AGROW>
                end
            end
            % routing
            P = network.initRoutingMatrix();
            for e = 1:size(dist, 1)
                u = dist(e, 1);
                v = dist(e, 2);
                r = vcls(u);
                if strcmp(fj.g(v).kind, 'sink')
                    s = r;
                else
                    s = vcls(v);
                end
                P{r, s}(fj.g(u).node, fj.g(v).node) = P{r, s}(fj.g(u).node, fj.g(v).node) + dist(e, 3);
            end
            network.link(P);
            res = struct('name', {}, 'servers', {}, 'node', {});
            for r = 1:length(self.resources)
                if ~isempty(fj.resNode{r})
                    res(end+1) = struct('name', self.resources{r}.name, 'servers', self.resources{r}.servers, 'node', fj.resNode{r}); %#ok<AGROW>
                end
            end
            for t = 1:nT
                if ~isempty(fj.taskNode{t})
                    res(end+1) = struct('name', self.transitions{t}.name, 'servers', self.transitions{t}.servers, 'node', fj.taskNode{t}); %#ok<AGROW>
                end
            end
            c = struct('network', network, 'target', 'forkjoin', 'k', self.closedCases);
            if closed
                c.mode = 'closed';
                c.lambda = NaN;
                c.restart = fj.g(1).node;
            else
                c.mode = 'open';
                c.lambda = 1 / self.arrivalProcess.getMean();
                c.restart = [];
            end
            c.tasks = tasks;
            c.tree = tree;
            c.joins = fj.joins;
            c.taskStation = cell(1, nT);
            for t = 1:nT
                if fj.taskVertex(t) > 0
                    c.taskStation{t} = fj.g(fj.taskVertex(t)).node;
                end
            end
            c.taskClass = clsOf;
            c.resources = res;
            self.compiled = c;
        end

        function fj = fjEmit(self, node, vin, vout, fj, network, useCount)
            % FJEMIT Add the flow graph of NODE between virtual vertices VIN and VOUT

            switch node.type
                case 'eps'
                    fj.E(end+1, :) = [vin, vout, 1, 0];
                case 'task'
                    t = node.t;
                    tr = self.transitions{t};
                    r = self.resourceIndex(tr);
                    if r > 0
                        if isempty(fj.resNode{r})
                            res = self.resources{r};
                            fj.resNode{r} = Queue(network, res.name, res.scheduling);
                            fj.resNode{r}.setNumberOfServers(res.servers);
                        end
                        nd = fj.resNode{r};
                    elseif isfinite(tr.servers)
                        nd = Queue(network, tr.name, SchedStrategy.FCFS);
                        nd.setNumberOfServers(tr.servers);
                        fj.taskNode{t} = nd;
                    else
                        nd = Delay(network, tr.name);
                    end
                    [v, fj] = WorkflowNet.fjVertex(fj, 'station', nd, t);
                    fj.taskVertex(t) = v;
                    fj.E(end+1, :) = [vin, v, 1, 0];
                    fj.E(end+1, :) = [v, vout, 1, 0];
                case 'seq'
                    cur = vin;
                    for j = 1:numel(node.kids)
                        if j == numel(node.kids)
                            nxt = vout;
                        else
                            [nxt, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                        end
                        fj = self.fjEmit(node.kids{j}, cur, nxt, fj, network, useCount);
                        cur = nxt;
                    end
                case 'xor'
                    for j = 1:numel(node.kids)
                        [b, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                        fj.E(end+1, :) = [vin, b, node.probs(j), 0];
                        fj = self.fjEmit(node.kids{j}, b, vout, fj, network, useCount);
                    end
                case 'loop'
                    [v1, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                    [v2, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                    [v3, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                    fj.E(end+1, :) = [vin, v1, 1, 0];
                    fj = self.fjEmit(node.kids{1}, v1, v2, fj, network, useCount);
                    fj.E(end+1, :) = [v2, v3, node.q, 0];
                    fj = self.fjEmit(node.kids{2}, v3, v1, fj, network, useCount);
                    fj.E(end+1, :) = [v2, vout, 1 - node.q, 0];
                case 'and'
                    fj.nfork = fj.nfork + 1;
                    fk = Fork(network, sprintf('%sfork%d', WorkflowNet.ReservedPrefix, fj.nfork));
                    jn = Join(network, sprintf('%sjoin%d', WorkflowNet.ReservedPrefix, fj.nfork), fk);
                    fj.joins{end+1} = jn;
                    [vf, fj] = WorkflowNet.fjVertex(fj, 'fork', fk, 0);
                    [vj, fj] = WorkflowNet.fjVertex(fj, 'join', jn, 0);
                    fj.E(end+1, :) = [vin, vf, 1, 0];
                    for j = 1:numel(node.kids)
                        [b, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                        [bo, fj] = WorkflowNet.fjVertex(fj, 'virt', [], 0);
                        fj.E(end+1, :) = [vf, b, 1, 1];
                        fj = self.fjEmit(node.kids{j}, b, bo, fj, network, useCount);
                        fj.E(end+1, :) = [bo, vj, 1, 0];
                    end
                    fj.E(end+1, :) = [vj, vout, 1, 0];
            end
        end

        function r = resourceIndex(self, tr)
            r = 0;
            if isempty(tr.resource)
                return;
            end
            for j = 1:length(self.resources)
                if self.resources{j} == tr.resource
                    r = j;
                    return;
                end
            end
        end

        function network = compileToSPN(self)
            % COMPILETOSPN Stochastic Petri net with a case-counter place
            %
            % Arrivals (open) or the k recirculating cases (closed) wait in
            % wfn_arrivals; the immediate wfn_start moves one into the source
            % and adds a token to wfn_cases, and the immediate wfn_end takes
            % the token in the sink together with one of wfn_cases. The mean
            % of wfn_cases is therefore the mean number of cases in the system.

            closed = self.closedCases > 0;
            [Pre, Post] = self.getIncidence();
            nP = length(self.places);
            nT = length(self.transitions);
            for t = 1:nT
                tr = self.transitions{t};
                if ~isempty(tr.resource)
                    for p = find(Pre(:, t))'
                        rivals = setdiff(find(Pre(p, :)), t);
                        if ~isempty(rivals)
                            line_error('LINE:unsupported:Structure', mfilename, ...
                                sprintf(['Task "%s" holds resource "%s" and competes for place "%s" with %s; in the SPN the ' ...
                                'resource is acquired by an immediate transition, which would always win that race.'], ...
                                tr.name, tr.resource.name, self.places{p}.name, self.nameList(self.transitions, rivals)));
                        end
                    end
                end
            end
            pre = WorkflowNet.ReservedPrefix;
            network = Network(sprintf('%s_spn', self.name));
            if ~closed
                source = Source(network, [pre 'source']);
                sink = Sink(network, [pre 'sink']);
            end
            pl = cell(1, nP);
            for p = 1:nP
                pl{p} = Place(network, self.places{p}.name);
            end
            pArr = Place(network, [pre 'arrivals']);
            pCnt = Place(network, [pre 'cases']);
            nR = length(self.resources);
            pRes = cell(1, nR);
            for r = 1:nR
                pRes{r} = Place(network, [pre 'res_' self.resources{r}.name]);
            end
            tr_ = cell(1, nT);
            acq = cell(1, nT);
            pBusy = cell(1, nT);
            for t = 1:nT
                tr_{t} = Transition(network, self.transitions{t}.name);
                if ~isempty(self.transitions{t}.resource)
                    acq{t} = Transition(network, [pre 'acq_' self.transitions{t}.name]);
                    pBusy{t} = Place(network, [pre 'busy_' self.transitions{t}.name]);
                end
            end
            tStart = Transition(network, [pre 'start']);
            tEnd = Transition(network, [pre 'end']);
            if closed
                % resource tokens are tokens of the same uncoloured class, so they count in the population
                nRes = 0;
                for r = 1:nR
                    nRes = nRes + self.resources{r}.servers;
                end
                jc = ClosedClass(network, 'Case', self.closedCases + nRes, pArr, 0);
            else
                jc = OpenClass(network, 'Case', 0);
                source.setArrival(jc, self.arrivalProcess);
            end
            R = network.initRoutingMatrix();
            % start and end
            m = tStart.addMode('start');
            tStart.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
            tStart.setEnablingConditions(m, jc, pArr, 1);
            tStart.setFiringOutcome(m, jc, pl{self.sourcePlace.index}, 1);
            tStart.setFiringOutcome(m, jc, pCnt, 1);
            R{1,1}(pArr, tStart) = 1;
            R{1,1}(tStart, pl{self.sourcePlace.index}) = 1;
            R{1,1}(tStart, pCnt) = 1;
            m = tEnd.addMode('end');
            tEnd.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
            tEnd.setEnablingConditions(m, jc, pl{self.sinkPlace.index}, 1);
            tEnd.setEnablingConditions(m, jc, pCnt, 1);
            R{1,1}(pl{self.sinkPlace.index}, tEnd) = 1;
            R{1,1}(pCnt, tEnd) = 1;
            if closed
                tEnd.setFiringOutcome(m, jc, pArr, 1);
                R{1,1}(tEnd, pArr) = 1;
            else
                tEnd.setFiringOutcome(m, jc, sink, 1);
                R{1,1}(tEnd, sink) = 1;
                R{1,1}(source, pArr) = 1;
            end
            busy = struct('name', {}, 'place', {});
            resInfo = struct('name', {}, 'servers', {}, 'busy', {});
            for r = 1:nR
                resInfo(r) = struct('name', self.resources{r}.name, 'servers', self.resources{r}.servers, 'busy', []);
            end
            for t = 1:nT
                w = self.transitions{t};
                r = self.resourceIndex(w);
                if r == 0
                    m = tr_{t}.addMode(w.name);
                    WorkflowNet.setTransitionTiming(tr_{t}, m, w, w.servers);
                    for p = find(Pre(:, t))'
                        tr_{t}.setEnablingConditions(m, jc, pl{p}, Pre(p, t));
                        R{1,1}(pl{p}, tr_{t}) = 1;
                    end
                    for p = find(Post(:, t))'
                        tr_{t}.setFiringOutcome(m, jc, pl{p}, Post(p, t));
                        R{1,1}(tr_{t}, pl{p}) = 1;
                    end
                else
                    ma = acq{t}.addMode(['acq_' w.name]);
                    acq{t}.setTimingStrategy(ma, TimingStrategy.IMMEDIATE);
                    acq{t}.setFiringWeights(ma, w.weight);
                    acq{t}.setFiringPriorities(ma, w.priority);
                    for p = find(Pre(:, t))'
                        acq{t}.setEnablingConditions(ma, jc, pl{p}, Pre(p, t));
                        R{1,1}(pl{p}, acq{t}) = 1;
                    end
                    acq{t}.setEnablingConditions(ma, jc, pRes{r}, 1);
                    R{1,1}(pRes{r}, acq{t}) = 1;
                    acq{t}.setFiringOutcome(ma, jc, pBusy{t}, 1);
                    R{1,1}(acq{t}, pBusy{t}) = 1;
                    m = tr_{t}.addMode(w.name);
                    WorkflowNet.setTransitionTiming(tr_{t}, m, w, Inf);
                    tr_{t}.setEnablingConditions(m, jc, pBusy{t}, 1);
                    R{1,1}(pBusy{t}, tr_{t}) = 1;
                    for p = find(Post(:, t))'
                        tr_{t}.setFiringOutcome(m, jc, pl{p}, Post(p, t));
                        R{1,1}(tr_{t}, pl{p}) = 1;
                    end
                    tr_{t}.setFiringOutcome(m, jc, pRes{r}, 1);
                    R{1,1}(tr_{t}, pRes{r}) = 1;
                    busy(end+1) = struct('name', w.name, 'place', pBusy{t}); %#ok<AGROW>
                    resInfo(r).busy(end+1) = numel(busy);
                end
            end
            network.link(R);
            for p = 1:nP
                pl{p}.setState(0);
            end
            pCnt.setState(0);
            for t = 1:nT
                if ~isempty(pBusy{t})
                    pBusy{t}.setState(0);
                end
            end
            for r = 1:nR
                pRes{r}.setState(self.resources{r}.servers);
            end
            if closed
                pArr.setState(self.closedCases);
            else
                pArr.setState(0);
            end
            c = struct('network', network, 'target', 'spn', 'k', self.closedCases);
            if closed
                c.mode = 'closed';
                c.lambda = NaN;
            else
                c.mode = 'open';
                c.lambda = 1 / self.arrivalProcess.getMean();
            end
            c.counter = pCnt;
            c.places = pl;
            c.busy = busy;
            c.resources = resInfo([resInfo.servers] > 0 & arrayfun(@(x) ~isempty(x.busy), resInfo));
            self.compiled = c;
        end

        function model = buildPlainNetwork(self, k)
            % BUILDPLAINNETWORK The net itself as a closed LINE Petri net, k tokens in the source

            [Pre, Post] = self.getIncidence();
            nP = length(self.places);
            nT = length(self.transitions);
            model = Network(self.name);
            pl = cell(1, nP);
            for p = 1:nP
                pl{p} = Place(model, self.places{p}.name);
            end
            tr = cell(1, nT);
            for t = 1:nT
                tr{t} = Transition(model, self.transitions{t}.name);
            end
            jc = ClosedClass(model, 'Case', k, pl{self.sourcePlace.index}, 0);
            R = model.initRoutingMatrix();
            for t = 1:nT
                w = self.transitions{t};
                m = tr{t}.addMode(w.name);
                WorkflowNet.setTransitionTiming(tr{t}, m, w, w.servers);
                for p = find(Pre(:, t))'
                    tr{t}.setEnablingConditions(m, jc, pl{p}, Pre(p, t));
                    R{1,1}(pl{p}, tr{t}) = 1;
                end
                for p = find(Post(:, t))'
                    tr{t}.setFiringOutcome(m, jc, pl{p}, Post(p, t));
                    R{1,1}(tr{t}, pl{p}) = 1;
                end
            end
            model.link(R);
            for p = 1:nP
                pl{p}.setState(k * (p == self.sourcePlace.index));
            end
        end
    end

    methods (Static)
        function net = fromPNML(filename, netName)
            % FROMPNML Create a WorkflowNet from a PNML file
            %
            % NET = FROMPNML(FILENAME, NETNAME) reads the net with pnml_load
            % and converts it with fromNetwork; the source and sink are found
            % from the structure. A file from another tool is untimed and reads
            % with every transition exponential at rate 1 (see pnml_load).

            if nargin < 2
                netName = '';
            end
            model = pnml_load(filename, netName);
            net = WorkflowNet.fromNetwork(model);
        end

        function net = fromNetwork(model)
            % FROMNETWORK Create a WorkflowNet from a LINE Petri net
            %
            % NET = FROMNETWORK(MODEL) copies the places, the transitions and
            % their arcs of a single-class Network made of Place and
            % Transition nodes. A transition must have exactly one mode and no
            % inhibitor arcs or firing-rate dependence, since a WF-net
            % transition has one firing rule. The result is validated.

            if ~isa(model, 'Network')
                line_error('LINE:input:Argument', mfilename, 'Argument must be a LINE Network object.');
            end
            if model.getNumberOfClasses() ~= 1
                line_error('LINE:unsupported:MultiClass', mfilename, ...
                    'A WF-net has uncoloured tokens; the Network must have exactly one class.');
            end
            net = WorkflowNet(sprintf('%s_wfn', model.name));
            nodes = model.getNodes();
            for i = 1:numel(nodes)
                nd = nodes{i};
                if isa(nd, 'Place')
                    st = nd.getState();
                    if isempty(st)
                        st = 0;
                    end
                    newPlace = net.addPlace(nd.name, sum(st(:)));
                    newPlace.networkPlace = nd;
                elseif ~isa(nd, 'Transition')
                    line_error('LINE:unsupported:Node', mfilename, ...
                        sprintf('Node "%s" is a %s; a WF-net holds only places and transitions.', nd.name, class(nd)));
                end
            end
            for i = 1:numel(nodes)
                nd = nodes{i};
                if ~isa(nd, 'Transition')
                    continue;
                end
                if nd.getNumberOfModes() ~= 1
                    line_error('LINE:unsupported:Transition', mfilename, ...
                        sprintf('Transition "%s" has %d modes; a WF-net transition has exactly one firing rule.', nd.name, nd.getNumberOfModes()));
                end
                if any(isfinite(nd.inhibitingConditions{1}(:)))
                    line_error('LINE:unsupported:Transition', mfilename, ...
                        sprintf('Transition "%s" has inhibitor arcs, which WF-nets do not have.', nd.name));
                end
                if ~isempty(nd.firingRateDependence{1})
                    line_error('LINE:unsupported:Transition', mfilename, ...
                        sprintf('Transition "%s" has a marking-dependent firing rate, which WF-net analysis does not support.', nd.name));
                end
                timing = nd.timingStrategies(1);
                if timing == TimingStrategy.IMMEDIATE
                    dist = Immediate.getInstance();
                else
                    dist = nd.distributions{1};
                end
                newT = net.addTransition(nd.name, dist, timing, nd.numberOfServers(1), ...
                    nd.firingPriorities(1), nd.firingWeights(1));
                newT.networkTransition = nd;
                Ein = nd.enablingConditions{1}(:, 1);
                Eout = nd.firingOutcomes{1}(:, 1);
                for j = find(Ein > 0)'
                    net.addArc(nodes{j}.name, nd.name, Ein(j));
                end
                for j = find(Eout > 0)'
                    if ~isa(nodes{j}, 'Place')
                        line_error('LINE:unsupported:Node', mfilename, ...
                            sprintf('Transition "%s" fires into "%s", which is not a place.', nd.name, nodes{j}.name));
                    end
                    net.addArc(nd.name, nodes{j}.name, Eout(j));
                end
            end
            net.validate();
        end

        function str = formatReport(report)
            % FORMATREPORT One-line summary of a soundness report

            if strcmp(report.verdict, 'sound')
                str = sprintf('%d-sound, %d reachable markings', report.k, report.stateSpaceSize);
                return;
            end
            str = strjoin(report.witnesses, '; ');
            if isempty(str)
                str = report.verdict;
            end
        end
    end

    methods (Static, Hidden)
        function str = nameList(objs, idx)
            names = cell(1, numel(idx));
            for j = 1:numel(idx)
                names{j} = ['"' objs{idx(j)}.name '"'];
            end
            str = strjoin(names, ', ');
            if isempty(str)
                str = 'none';
            end
        end

        function visited = bfs(A, starts)
            n = size(A, 1);
            visited = false(1, n);
            visited(starts) = true;
            queue = starts(:)';
            while ~isempty(queue)
                cur = queue(1);
                queue(1) = [];
                nxt = find(A(cur, :) & ~visited);
                visited(nxt) = true;
                queue = [queue, nxt]; %#ok<AGROW>
            end
        end

        function deg = enablingDegree(Pre, m)
            nT = size(Pre, 2);
            deg = zeros(1, nT);
            for t = 1:nT
                ins = find(Pre(:, t))';
                deg(t) = min(floor(m(ins) ./ Pre(ins, t)'));
            end
        end

        function [M, E, status, witness] = untimedReachability(Pre, C, m0, cap)
            % UNTIMEDREACHABILITY Breadth-first reachability graph of a P/T net
            %
            % E rows are [from, to, transition]. STATUS is 'complete', 'cap'
            % or 'unbounded'; for the latter WITNESS holds the covering
            % marking and the ancestor it strictly covers.

            nP = numel(m0);
            nT = size(Pre, 2);
            keys = containers.Map('KeyType', 'char', 'ValueType', 'double');
            M = zeros(min(cap, 1024), nP);
            parent = zeros(min(cap, 1024), 1);
            M(1, :) = m0;
            parent(1) = 0;
            n = 1;
            keys(sprintf('%d,', m0)) = 1;
            E = zeros(0, 3);
            status = 'complete';
            witness = [];
            head = 1;
            while head <= n
                m = M(head, :);
                for t = 1:nT
                    if all(m' >= Pre(:, t))
                        m2 = m + C(:, t)';
                        key = sprintf('%d,', m2);
                        if isKey(keys, key)
                            to = keys(key);
                        else
                            a = head;
                            while a > 0
                                if all(m2 >= M(a, :)) && any(m2 > M(a, :))
                                    status = 'unbounded';
                                    witness = [m2; M(a, :)];
                                    M = M(1:n, :);
                                    return;
                                end
                                a = parent(a);
                            end
                            if n >= cap
                                status = 'cap';
                                M = M(1:n, :);
                                return;
                            end
                            n = n + 1;
                            if n > size(M, 1)
                                M = [M; zeros(size(M, 1), nP)]; %#ok<AGROW>
                                parent = [parent; zeros(numel(parent), 1)]; %#ok<AGROW>
                            end
                            M(n, :) = m2;
                            parent(n) = head;
                            keys(key) = n;
                            to = n;
                        end
                        E(end+1, :) = [head, to, t]; %#ok<AGROW>
                    end
                end
                head = head + 1;
            end
            M = M(1:n, :);
        end

        function y = afterFiring(m, ph, dc, t, Pre, ord)
            % AFTERFIRING Marking and phases after transition T fires
            %
            % Phases of transitions disabled by the firing are dropped
            % (enabling memory), and so is the phase of T itself, which
            % starts a fresh firing if it is still enabled.

            m2 = m + dc;
            deg = WorkflowNet.enablingDegree(Pre, m2);
            ph2 = ph;
            ph2(deg == 0) = 0;
            ph2(t) = 0;
            ph2(ord <= 1) = 0;
            y = [m2, ph2];
        end

        function [alpha, S] = phRepresentation(dist, name)
            if isa(dist, 'Markovian') && ~isa(dist, 'MarkovModulated') && ~isa(dist, 'ME') ...
                    && ~isa(dist, 'RAP') && ~isa(dist, 'MMDP')
                alpha = dist.getInitProb();
                S = dist.getSubgenerator();
                alpha = alpha(:)';
                if abs(sum(alpha) - 1) > GlobalConstants.CoarseTol || any(alpha < -GlobalConstants.FineTol)
                    line_error('LINE:unsupported:Distribution', mfilename, ...
                        sprintf('The firing law of transition "%s" has a defective or negative initial vector.', name));
                end
            else
                line_error('LINE:unsupported:Distribution', mfilename, ...
                    sprintf(['Transition "%s" has a %s firing law; the exact single-case analysis needs a phase-type ' ...
                    'law (Exp, Erlang, HyperExp, Coxian, Cox2, APH, PH). Compile with toNetwork(''spn'') and use a ' ...
                    'simulator (SolverSSA, SolverLDES) for other laws.'], name, class(dist)));
            end
        end

        function F = phCdf(alpha, Q, t)
            F = zeros(size(t));
            e = ones(size(Q, 1), 1);
            for j = 1:numel(t)
                if t(j) <= 0
                    F(j) = 1 - sum(alpha);
                else
                    F(j) = 1 - alpha * expm(Q * t(j)) * e;
                end
            end
        end

        function x = phQuantile(alpha, Q, q, mu)
            x = zeros(size(q));
            for j = 1:numel(q)
                if ~(q(j) > 0 && q(j) < 1)
                    line_error('LINE:input:Argument', mfilename, 'Percentile levels must lie in (0,1).');
                end
                if WorkflowNet.phCdf(alpha, Q, 0) >= q(j)
                    x(j) = 0;
                    continue;
                end
                hi = mu;
                while WorkflowNet.phCdf(alpha, Q, hi) < q(j)
                    hi = 2 * hi;
                end
                lo = 0;
                for it = 1:200
                    mid = (lo + hi) / 2;
                    if WorkflowNet.phCdf(alpha, Q, mid) < q(j)
                        lo = mid;
                    else
                        hi = mid;
                    end
                    if hi - lo <= 1e-12 * max(1, hi)
                        break;
                    end
                end
                x(j) = (lo + hi) / 2;
            end
        end

        function [ok, why] = choiceResolvable(comp, headImm, headPrio, placeName)
            ok = all(headImm(comp)) && all(headPrio(comp) == headPrio(comp(1)));
            why = '';
            if ~ok
                why = sprintf(['the choice at place "%s" is not resolved by immediate transitions of equal priority, so ' ...
                    'it is a race or a priority choice that the block structure cannot express'], placeName);
            end
        end

        function n = treeEps()
            n = struct('type', 'eps', 't', 0, 'kids', {{}}, 'probs', [], 'q', 0);
        end

        function n = treeSeq(parts)
            kids = {};
            for j = 1:numel(parts)
                p = parts{j};
                switch p.type
                    case 'eps'
                    case 'seq'
                        kids = [kids, p.kids]; %#ok<AGROW>
                    otherwise
                        kids{end+1} = p; %#ok<AGROW>
                end
            end
            n = WorkflowNet.treeCollapse('seq', kids, []);
        end

        function n = treeAnd(parts)
            kids = {};
            for j = 1:numel(parts)
                p = parts{j};
                switch p.type
                    case 'eps'
                    case 'and'
                        kids = [kids, p.kids]; %#ok<AGROW>
                    otherwise
                        kids{end+1} = p; %#ok<AGROW>
                end
            end
            n = WorkflowNet.treeCollapse('and', kids, []);
        end

        function n = treeXor(parts, probs)
            kids = {};
            pr = [];
            for j = 1:numel(parts)
                p = parts{j};
                if strcmp(p.type, 'xor')
                    kids = [kids, p.kids]; %#ok<AGROW>
                    pr = [pr, probs(j) * p.probs]; %#ok<AGROW>
                else
                    kids{end+1} = p; %#ok<AGROW>
                    pr(end+1) = probs(j); %#ok<AGROW>
                end
            end
            if all(cellfun(@(x) strcmp(x.type, 'eps'), kids))
                n = WorkflowNet.treeEps();
            else
                n = struct('type', 'xor', 't', 0, 'kids', {kids}, 'probs', pr, 'q', 0);
            end
        end

        function n = treeLoop(doPart, redoPart, q)
            n = struct('type', 'loop', 't', 0, 'kids', {{doPart, redoPart}}, 'probs', [], 'q', q);
        end

        function n = treeCollapse(type, kids, probs)
            if isempty(kids)
                n = WorkflowNet.treeEps();
            elseif numel(kids) == 1
                n = kids{1};
            else
                n = struct('type', type, 't', 0, 'kids', {kids}, 'probs', probs, 'q', 0);
            end
        end

        function [name, st] = wfAux(st)
            st.naux = st.naux + 1;
            name = sprintf('%saux_%d', WorkflowNet.ReservedPrefix, st.naux);
            st.wf.addActivity(name, Immediate.getInstance());
        end

        function [v, fj] = fjVertex(fj, kind, node, cls)
            v = numel(fj.g) + 1;
            fj.g(v).kind = kind;
            fj.g(v).node = node;
            fj.g(v).cls = cls;
            fj.g(v).name = '';
        end

        function [fj, dist] = fjResolve(fj, network)
            % FJRESOLVE Eliminate virtual vertices; route a fork branch through a Router when it is not deterministic
            %
            % DIST rows are [from, to, probability] between physical vertices.

            nv = numel(fj.g);
            isVirt = strcmp({fj.g.kind}, 'virt');
            W = sparse(fj.E(:, 1), fj.E(:, 2), fj.E(:, 3), nv, nv);
            iv = find(isVirt);
            ip = find(~isVirt);
            Pvv = W(iv, iv);
            Pvp = W(iv, ip);
            Iv = speye(numel(iv)) - Pvv;
            if condest(Iv) > 1 / GlobalConstants.FineTol
                line_error('LINE:unsupported:Structure', mfilename, ...
                    'The net has a loop of zero-time choices that repeats with probability one, so a case never leaves it.');
            end
            Res = full(Iv \ Pvp);
            vpos = zeros(1, nv);
            vpos(iv) = 1:numel(iv);
            ppos = zeros(1, nv);
            ppos(ip) = 1:numel(ip);
            dist = zeros(0, 3);
            nrouter = 0;
            for u = ip
                if strcmp(fj.g(u).kind, 'sink')
                    continue;
                end
                outs = find(fj.E(:, 1) == u)';
                if strcmp(fj.g(u).kind, 'fork')
                    for e = outs
                        b = fj.E(e, 2);
                        d = Res(vpos(b), :);
                        tgt = find(d > GlobalConstants.FineTol);
                        if numel(tgt) == 1 && abs(d(tgt) - 1) < GlobalConstants.FineTol
                            dist(end+1, :) = [u, ip(tgt), 1]; %#ok<AGROW>
                        else
                            nrouter = nrouter + 1;
                            rt = Router(network, sprintf('%srouter%d', WorkflowNet.ReservedPrefix, nrouter));
                            [r, fj] = WorkflowNet.fjVertex(fj, 'router', rt, 0);
                            dist(end+1, :) = [u, r, 1]; %#ok<AGROW>
                            for j = tgt
                                dist(end+1, :) = [r, ip(j), d(j)]; %#ok<AGROW>
                            end
                        end
                    end
                else
                    d = zeros(1, numel(ip));
                    for e = outs
                        v = fj.E(e, 2);
                        if isVirt(v)
                            d = d + fj.E(e, 3) * Res(vpos(v), :);
                        else
                            d(ppos(v)) = d(ppos(v)) + fj.E(e, 3);
                        end
                    end
                    for j = find(d > GlobalConstants.FineTol)
                        dist(end+1, :) = [u, ip(j), d(j)]; %#ok<AGROW>
                    end
                end
            end
        end

        function [x, jidx] = fjTreeTime(node, c, R, st, jidx)
            % FJTREETIME Mean case time through NODE from the per-visit response times of a fork-join network
            %
            % An AND block takes the mean of its branch times plus the response time of its join: a
            % join reports the synchronisation wait averaged over the sibling tasks, one per branch,
            % and every sibling leaves the block when the last one arrives. Joins are visited in the
            % preorder fjEmit created them in.

            switch node.type
                case 'eps'
                    x = 0;
                case 'task'
                    x = R(st(c.taskStation{node.t}), c.taskClass(node.t));
                case 'seq'
                    x = 0;
                    for j = 1:numel(node.kids)
                        [y, jidx] = WorkflowNet.fjTreeTime(node.kids{j}, c, R, st, jidx);
                        x = x + y;
                    end
                case 'xor'
                    x = 0;
                    for j = 1:numel(node.kids)
                        [y, jidx] = WorkflowNet.fjTreeTime(node.kids{j}, c, R, st, jidx);
                        x = x + node.probs(j) * y;
                    end
                case 'loop'
                    [d, jidx] = WorkflowNet.fjTreeTime(node.kids{1}, c, R, st, jidx);
                    [r, jidx] = WorkflowNet.fjTreeTime(node.kids{2}, c, R, st, jidx);
                    x = (d + node.q * r) / (1 - node.q);
                case 'and'
                    jidx = jidx + 1;
                    jn = c.joins{jidx};
                    y = zeros(1, numel(node.kids));
                    for j = 1:numel(node.kids)
                        [y(j), jidx] = WorkflowNet.fjTreeTime(node.kids{j}, c, R, st, jidx);
                    end
                    x = mean(y) + R(st(jn), 1);   % fjEmit routes every task into a join in the case class
            end
        end

        function setTransitionTiming(lineT, m, w, servers)
            if w.timing == TimingStrategy.IMMEDIATE
                lineT.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
                lineT.setFiringWeights(m, w.weight);
                lineT.setFiringPriorities(m, w.priority);
            else
                lineT.setTimingStrategy(m, TimingStrategy.TIMED);
                lineT.setDistribution(m, w.distribution);
                lineT.setNumberOfServers(m, servers);
                lineT.setFiringPriorities(m, w.priority);
            end
        end
    end
end
