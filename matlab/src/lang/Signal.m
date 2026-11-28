classdef Signal < JobClass
    % Signal Job class representing a signal (e.g., negative customer in G-networks)
    %
    % Signal is a placeholder class that automatically resolves to OpenSignal
    % or ClosedSignal based on the network structure. Users can simply use
    % Signal in both open and closed networks - the resolution happens when
    % the model is finalized (during getStruct/refreshStruct).
    %
    % @brief Job class for modeling signals in G-networks and related models
    %
    % Key characteristics:
    % - Automatically resolves to OpenSignal or ClosedSignal
    % - Supports different signal types (NEGATIVE, REPLY, CATASTROPHE)
    % - NEGATIVE signals remove jobs from destination queues
    % - CATASTROPHE signals reset the state of queues
    % - Used in G-networks (Gelenbe networks)
    %
    % Signal types:
    % - SignalType.NEGATIVE: Removes a job from the destination queue
    % - SignalType.REPLY: Triggers a reply action
    % - SignalType.CATASTROPHE: Resets destination queue to empty state
    %
    % Example (Open Network):
    % @code
    % model = Network('GNetwork');
    % source = Source(model, 'Source');
    % sink = Sink(model, 'Sink');
    % queue = Queue(model, 'Queue', SchedStrategy.FCFS);
    % posClass = OpenClass(model, 'Positive');       % Normal customers
    % negClass = Signal(model, 'Negative', SignalType.NEGATIVE);  % Resolves to OpenSignal
    % source.setArrival(posClass, Exp(1.0));
    % source.setArrival(negClass, Exp(0.3));
    % @endcode
    %
    % Example (Closed Network):
    % @code
    % model = Network('ClosedGNetwork');
    % delay = Delay(model, 'Think');
    % queue = Queue(model, 'Queue', SchedStrategy.FCFS);
    % jobClass = ClosedClass(model, 'Job', 5, delay);
    % replySignal = Signal(model, 'Reply', SignalType.REPLY).forJobClass(jobClass);  % Resolves to ClosedSignal
    % @endcode
    %
    % Reference: Gelenbe, E. (1991). "Product-form queueing networks with
    %            negative and positive customers", Journal of Applied Probability
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        signalType           % SignalType constant (NEGATIVE, REPLY, CATASTROPHE)
        targetJobClass       % JobClass that this signal is associated with (for REPLY: the class to unblock)
        removalDistribution  % DiscreteDistribution for number of removals (empty = remove exactly 1)
        removalPolicy        % RemovalPolicy constant (RANDOM, FCFS, LCFS)
        triggerRouting = struct('from', {}, 'to', {}, 'prob', {}) % TRIGGER only: where a removed job moves (see setTriggerRouting)
        model                % Reference to the Network model
    end

    methods

        %Constructor
        function self = Signal(model, name, signalType, prio, removalDistribution, removalPolicy)
            % SIGNAL Create a signal class instance
            %
            % @brief Creates a Signal class for G-network modeling
            % @param model Network model to add the signal class to
            % @param name String identifier for the signal class
            % @param signalType SignalType constant (REQUIRED: NEGATIVE, REPLY, or CATASTROPHE)
            % @param prio Optional priority level (default: 0)
            % @param removalDistribution Optional discrete distribution for batch removals (default: [])
            % @param removalPolicy Optional RemovalPolicy constant (default: RemovalPolicy.RANDOM)
            % @return self Signal instance ready for arrival specification

            if nargin < 3 || isempty(signalType)
                line_error(mfilename, 'signalType is required. Use SignalType.NEGATIVE, SignalType.REPLY, or SignalType.CATASTROPHE.');
            end
            if nargin < 6 || isempty(removalPolicy)
                removalPolicy = RemovalPolicy.RANDOM;
            end
            if nargin < 5
                removalDistribution = [];
            end
            if nargin < 4 || isempty(prio)
                prio = 0;
            end

            % Initialize as JobClass (type will be determined during resolution)
            self@JobClass(JobClassType.OPEN, name);  % Default to OPEN, resolved later
            self.priority = prio;
            self.signalType = signalType;
            self.targetJobClass = [];
            self.removalDistribution = removalDistribution;
            self.removalPolicy = removalPolicy;
            self.model = model;

            % Register with the model
            model.addJobClass(self);

            % Set default routing for this class at all nodes
            for i = 1:length(model.nodes)
                if isa(model.nodes{i}, 'Join')
                    model.nodes{i}.setStrategy(self, JoinStrategy.STD);
                    model.nodes{i}.setRequired(self, -1);
                end
                if ~isempty(model.nodes{i})
                    model.nodes{i}.setRouting(self, RoutingStrategy.RAND);
                end
            end

            % Java interop is handled during resolution
        end

        function concrete = resolve(self, isOpen, refstat)
            % RESOLVE Resolve this Signal placeholder to OpenSignal or ClosedSignal
            %
            % @param isOpen true if the network is open (has Source node)
            % @param refstat Reference station for closed networks (ignored for open)
            % @return concrete OpenSignal or ClosedSignal instance

            % Save properties before replacing the placeholder
            savedIndex = self.index;
            savedName = self.name;
            savedTargetJobClass = self.targetJobClass;

            % Everything a node holds per class, outputStrategy above all, is
            % stored by class index and is not renumbered when a class moves.
            % Resolving a signal at a new index therefore reassigns another
            % class's routing: with two signals the second one's routes were
            % overwritten by the first's, leaving its station unreachable and
            % its reply lost. So snapshot the routing, put the concrete signal
            % back in the placeholder's slot, and restore the snapshot: the
            % index it occupies never changes.
            savedOutputStrategy = cell(1, length(self.model.nodes));
            for n = 1:length(self.model.nodes)
                node = self.model.nodes{n};
                if ~isempty(node.output) && isprop(node.output, 'outputStrategy')
                    savedOutputStrategy{n} = node.output.outputStrategy;
                end
            end

            % The placeholder must go before the concrete signal is created,
            % since addJobClass rejects a duplicate name.
            placeholderIdx = find(cellfun(@(c) c == self, self.model.classes), 1);
            if isempty(placeholderIdx)
                placeholderIdx = savedIndex;
            else
                self.model.classes(placeholderIdx) = [];
            end

            % Create concrete signal (constructor will add it to model.classes)
            if isOpen
                concrete = OpenSignal(self.model, savedName, self.signalType, self.priority);
            else
                concrete = ClosedSignal(self.model, savedName, self.signalType, refstat, ...
                    self.priority, self.removalDistribution, self.removalPolicy);
            end

            appendedIdx = find(cellfun(@(c) c == concrete, self.model.classes), 1);
            if ~isempty(appendedIdx)
                self.model.classes(appendedIdx) = [];
            end
            isColumn = size(self.model.classes, 2) == 1;
            cls = self.model.classes(:).';
            cls = [cls(1:placeholderIdx-1), {concrete}, cls(placeholderIdx:end)];
            if isColumn
                cls = cls.';
            end
            self.model.classes = cls;
            for c = 1:length(self.model.classes)
                self.model.classes{c}.index = c;
            end

            for n = 1:length(self.model.nodes)
                if ~isempty(savedOutputStrategy{n})
                    self.model.nodes{n}.output.outputStrategy = savedOutputStrategy{n};
                end
            end

            % Copy over targetJobClass association
            if ~isempty(savedTargetJobClass)
                concrete.forJobClass(savedTargetJobClass);
            end

            % Copy removal configuration (both OpenSignal and ClosedSignal have these now)
            concrete.removalDistribution = self.removalDistribution;
            concrete.removalPolicy = self.removalPolicy;
            concrete.triggerRouting = self.triggerRouting;
        end

        function type = getSignalType(self)
            % GETSIGNALTYPE Get the signal type
            %
            % @return type The SignalType of this signal class
            type = self.signalType;
        end

        function self = forJobClass(self, jobClass)
            % FORJOBCLASS Associate this signal with a job class
            %
            % self = FORJOBCLASS(self, jobClass) associates this signal with
            % the specified job class. For REPLY signals, this specifies which
            % job class's servers will be unblocked when this signal arrives.
            %
            % @param jobClass The JobClass to associate with this signal
            % @return self The modified Signal instance (for chaining)
            %
            % Example:
            %   replySignal = Signal(model, 'Reply', SignalType.REPLY).forJobClass(reqClass);

            self.targetJobClass = jobClass;

            % Only a REPLY signal establishes the synchronous-call link:
            % for a NEGATIVE or CATASTROPHE signal forJobClass merely names the
            % victim class, and setting replySignalClass there made
            % sn.syncreply >= 0, so the state layer reserved a held-server
            % counter and rejected every non-FCFS station.
            if ~isempty(jobClass) && self.signalType == SignalType.REPLY
                jobClass.replySignalClass = self;
            end
        end

        function jobClass = getTargetJobClass(self)
            % GETTARGETJOBCLASS Get the associated job class
            %
            % @return jobClass The JobClass associated with this signal
            jobClass = self.targetJobClass;
        end

        function idx = getTargetJobClassIndex(self)
            % GETTARGETJOBCLASSINDEX Get the index of the associated job class
            %
            % @return idx Index of the associated JobClass, or -1 if none
            if isempty(self.targetJobClass)
                idx = -1;
            else
                idx = self.targetJobClass.index;
            end
        end

        function dist = getRemovalDistribution(self)
            % GETREMOVALDISTRIBUTION Get the removal distribution
            %
            % @return dist The discrete distribution for batch removals
            dist = self.removalDistribution;
        end

        function self = setRemovalDistribution(self, dist)
            % SETREMOVALDISTRIBUTION Set the removal distribution
            %
            % @param dist DiscreteDistribution for number of removals
            self.removalDistribution = dist;
        end

        function policy = getRemovalPolicy(self)
            % GETREMOVALPOLICY Get the removal policy
            %
            % @return policy The RemovalPolicy constant
            policy = self.removalPolicy;
        end

        function self = setRemovalPolicy(self, policy)
            % SETREMOVALPOLICY Set the removal policy
            %
            % @param policy RemovalPolicy constant (RANDOM, FCFS, LCFS)
            self.removalPolicy = policy;
        end

        function b = isCatastrophe(self)
            % ISCATASTROPHE Check if this is a catastrophe signal
            %
            % @return b true if signalType is SignalType.CATASTROPHE
            b = (self.signalType == SignalType.CATASTROPHE);
        end


        function self = setTriggerRouting(self, fromNode, toNode, prob)
            % SETTRIGGERROUTING Set where a TRIGGER signal moves the job it removes
            %
            % self = SETTRIGGERROUTING(self, fromNode, toNode, prob): when this
            % signal arrives at station FROMNODE and finds it non-empty, it
            % removes one job (chosen by the removal policy) and sends it, with
            % its class unchanged, to station TONODE with probability PROB.
            % With the remaining probability 1 - sum_k PROB(fromNode, k) the
            % job leaves the network, as under a NEGATIVE signal. A signal that
            % finds FROMNODE empty vanishes. This is Gelenbe's triggered
            % customer movement (J. Appl. Prob. 30(3):742-748, 1993), the
            % Q(i,j) matrix of that paper.
            %
            % Prototype: only SolverCTMC supports SignalType.TRIGGER.
            %
            % @param fromNode Station where the signal acts
            % @param toNode Station that receives the moved job
            % @param prob Probability of moving to toNode, in [0,1]
            % @return self The modified signal (for chaining)
            if self.signalType ~= SignalType.TRIGGER
                line_error(mfilename, 'setTriggerRouting requires a signal of type SignalType.TRIGGER.');
            end
            if ~isa(fromNode, 'Station') || ~isa(toNode, 'Station')
                line_error(mfilename, 'setTriggerRouting: fromNode and toNode must be stations.');
            end
            if isa(toNode, 'Source')
                line_error(mfilename, 'setTriggerRouting: toNode cannot be a Source.');
            end
            if ~isscalar(prob) || ~isfinite(prob) || prob < 0 || prob > 1
                line_error(mfilename, 'setTriggerRouting: prob must be a scalar in [0,1].');
            end
            for t = 1:numel(self.triggerRouting)
                if self.triggerRouting(t).from == fromNode && self.triggerRouting(t).to == toNode
                    self.triggerRouting(t).prob = prob;
                    return
                end
            end
            self.triggerRouting(end+1) = struct('from', fromNode, 'to', toNode, 'prob', prob);
        end
    end

end
