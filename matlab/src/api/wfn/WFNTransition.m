classdef WFNTransition < handle
    % WFNTransition - A transition in a Workflow Net.
    %
    % WFNTransition represents a transition in a workflow net, which can
    % consume tokens from input places and produce tokens to output places.
    % A transition can be timed (with a service time distribution) or
    % immediate (fires instantly when enabled).
    %
    % Properties:
    %   name             - Transition name
    %   distribution     - Service time distribution (for timed transitions)
    %   timing           - Timing strategy (TIMED or IMMEDIATE)
    %   servers          - Number of servers
    %   priority         - Firing priority
    %   weight           - Firing weight (for probabilistic choices)
    %   index            - Internal index
    %   workflowNet      - Parent WorkflowNet
    %   resource         - Assigned WFNResource (if any)
    %   workflowActivity - Corresponding WorkflowActivity (if compiled to Workflow)
    %   networkTransition - Corresponding Transition in compiled Network (if any)
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        name;
        distribution = Exp(1);
        timing = TimingStrategy.TIMED;
        servers = 1;
        priority = 1;
        weight = 1;
        index = 0;
    end

    properties (SetAccess = private)
        workflowNet;
    end

    properties (Hidden)
        resource = [];
        workflowActivity;
        networkTransition;
    end

    methods
        function self = WFNTransition(workflowNet, name, distribution, timing, servers, priority, weight)
            % WFNTransition Create a new WFNTransition
            %
            % SELF = WFNTransition(WORKFLOWNET, NAME, DISTRIBUTION, TIMING, SERVERS, PRIORITY, WEIGHT)

            if nargin < 2
                line_error('LINE:input:Argument', mfilename, ...
                    'WorkflowNet and name are required.');
            end

            self.workflowNet = workflowNet;
            self.name = name;

            if nargin >= 3
                self.distribution = distribution;
            end
            if nargin >= 4
                self.timing = timing;
            end
            if nargin >= 5
                self.servers = servers;
            end
            if nargin >= 6
                self.priority = priority;
            end
            if nargin >= 7
                self.weight = weight;
            end
        end

        function setDistribution(self, distribution)
            % SETDISTRIBUTION Set the service time distribution
            %
            % SETDISTRIBUTION(SELF, DISTRIBUTION)

            if ~isa(distribution, 'Distribution')
                line_error('LINE:input:Argument', mfilename, ...
                    'Distribution must be a LINE Distribution object.');
            end
            self.distribution = distribution;
        end

        function setTiming(self, timing)
            % SETTIMING Set the timing strategy
            %
            % SETTIMING(SELF, TIMING)

            if ~isequal(timing, TimingStrategy.TIMED) && ~isequal(timing, TimingStrategy.IMMEDIATE)
                line_error('LINE:input:Argument', mfilename, ...
                    'Timing must be TimingStrategy.TIMED or TimingStrategy.IMMEDIATE.');
            end
            self.timing = timing;
        end

        function setServers(self, servers)
            % SETSERVERS Set the number of servers
            %
            % SETSERVERS(SELF, SERVERS)

            if servers < 1
                line_error('LINE:input:Argument', mfilename, ...
                    'Number of servers must be at least 1.');
            end
            self.servers = servers;
        end

        function setPriority(self, priority)
            % SETPRIORITY Set the firing priority
            %
            % SETPRIORITY(SELF, PRIORITY)

            if priority <= 0
                line_error('LINE:input:Argument', mfilename, ...
                    'Priority must be positive.');
            end
            self.priority = priority;
        end

        function setWeight(self, weight)
            % SETWEIGHT Set the firing weight
            %
            % SETWEIGHT(SELF, WEIGHT)

            if weight <= 0
                line_error('LINE:input:Argument', mfilename, ...
                    'Weight must be positive.');
            end
            self.weight = weight;
        end

        function tf = isTimed(self)
            % ISTIMED Check if transition is timed
            %
            % TF = ISTIMED(SELF)

            tf = isequal(self.timing, TimingStrategy.TIMED);
        end

        function tf = isImmediate(self)
            % ISIMMEDIATE Check if transition is immediate
            %
            % TF = ISIMMEDIATE(SELF)

            tf = isequal(self.timing, TimingStrategy.IMMEDIATE);
        end
    end
end
