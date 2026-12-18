classdef Transition < StatefulNode
    % A class for a stochastic Petri net transition
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        enablingConditions;
        inhibitingConditions;
        modes;
        modeNames;
        numberOfServers;
        timingStrategies;
        distributions;
        firingPriorities;
        firingWeights;
        firingOutcomes;
        firingRateDependence;
        fluidRates;            % per mode, (F x 2) rows [place node index, flow per running server]
        fluidGuards;           % per mode, (G x 3) rows [place node index, op (+1 '>=', -1 '<='), threshold]
        fluidImpulses;         % per mode, (F x 2) rows [place node index, jump on firing]
        fluidRateDependence;   % per mode, struct array with fields node, fun
        fluidFlowDependence;   % per mode, struct array with fields node, fun, read
        cap;
    end

    methods
        function self = Transition(model,name)
            % TRANSITION(MODEL, NAME)

            self@StatefulNode(name);
            if model.isMatlabNative()
                classes = model.getClasses();
                self.input = Enabling(classes);
                self.output = Firing(classes);
                self.cap = Inf; % Compatible with other nodes

                self.setModel(model);
                self.model.addNode(self);

                self.server = Timing();

                self.enablingConditions = [];
                self.inhibitingConditions = [];
                self.modeNames = {};
                self.numberOfServers = [];
                self.timingStrategies = [];
                self.distributions = {};
                self.firingPriorities = [];
                self.firingWeights = [];
                self.firingOutcomes = [];
                self.firingRateDependence = {};
                self.fluidRates = {};
                self.fluidGuards = {};
                self.fluidImpulses = {};
                self.fluidRateDependence = {};
                self.fluidFlowDependence = {};
            elseif model.isJavaNative()
                self.setModel(model);
                self.obj = jline.lang.nodes.Transition(model.obj, name);
                self.index = model.obj.getNodeIndex(self.obj);
            end
        end

        function self = init(self)
            % SELF = INIT()

            nclasses = length(self.model.getClasses());
            nnodes = length(self.model.getNodes());

            self.enablingConditions = cell(self.getNumberOfModes);
            self.inhibitingConditions = cell(self.getNumberOfModes);
            self.firingOutcomes = cell(self.getNumberOfModes);
            for m=1:self.getNumberOfModes
                self.enablingConditions{m} = zeros(nnodes,nclasses);
                self.inhibitingConditions{m} = Inf*ones(nnodes,nclasses); % Inf = no inhibitor arc (never inhibits); zeros would inhibit at >=0 tokens, i.e. always
                self.firingOutcomes{m} = zeros(nnodes,nclasses);
            end
            self.numberOfServers = ones(1,self.getNumberOfModes);
            self.timingStrategies = repmat(TimingStrategy.TIMED,1,self.getNumberOfModes);
            self.firingWeights = ones(1,self.getNumberOfModes);
            self.firingPriorities = ones(1,self.getNumberOfModes);
            self.distributions = cell(1, self.getNumberOfModes);
            self.distributions(:) = {Exp(1)};
            % Empty == unit multiplier (marking-independent firing rate).
            self.firingRateDependence = cell(1, self.getNumberOfModes);
            self.fluidRates = repmat({zeros(0,2)}, 1, self.getNumberOfModes);
            self.fluidGuards = repmat({zeros(0,3)}, 1, self.getNumberOfModes);
            self.fluidImpulses = repmat({zeros(0,2)}, 1, self.getNumberOfModes);
            self.fluidRateDependence = repmat({struct('node',{},'fun',{})}, 1, self.getNumberOfModes);
            self.fluidFlowDependence = repmat({struct('node',{},'fun',{},'read',{})}, 1, self.getNumberOfModes);
        end

        function mode = addMode(self, modeName, timingStrategy, distribution)
            % MODE = ADDMODE(MODENAME)
            % MODE = ADDMODE(MODENAME, TIMINGSTRATEGY)
            % MODE = ADDMODE(MODENAME, TimingStrategy.TIMED, DISTRIBUTION)
            %
            % Adds a firing mode. The optional TIMINGSTRATEGY is shorthand
            % for a following setTimingStrategy(MODE, TIMINGSTRATEGY), and the
            % optional DISTRIBUTION, allowed only for a TIMED mode, for a
            % following setDistribution(MODE, DISTRIBUTION).
            if nargin >= 4 && timingStrategy ~= TimingStrategy.TIMED
                line_error('LINE:input:Argument', mfilename, 'A firing distribution can only be given in addMode for a TIMED mode; an IMMEDIATE mode fires in zero time.');
            end
            nclasses = length(self.model.getClasses());
            nnodes = length(self.model.getNodes());
            self.modeNames{end+1} = modeName;
            self.enablingConditions{end+1} = zeros(nnodes,nclasses);
            self.inhibitingConditions{end+1} = Inf*ones(nnodes,nclasses);
            self.numberOfServers(end+1) = 1;
            self.timingStrategies(end+1) = TimingStrategy.TIMED;
            self.firingWeights(end+1) = 1.0;
            self.firingPriorities(end+1) = 1.0;
            self.distributions{end+1} = Exp(1);
            self.firingOutcomes{end+1} = zeros(nnodes,nclasses);
            self.firingRateDependence{end+1} = [];
            self.fluidRates{end+1} = zeros(0,2);
            self.fluidGuards{end+1} = zeros(0,3);
            self.fluidImpulses{end+1} = zeros(0,2);
            self.fluidRateDependence{end+1} = struct('node',{},'fun',{});
            self.fluidFlowDependence{end+1} = struct('node',{},'fun',{},'read',{});
            mode = Mode(self,modeName);
            self.modes{end+1} = mode;
            if nargin >= 3
                self.setTimingStrategy(mode, timingStrategy);
            end
            if nargin >= 4
                self.setDistribution(mode, distribution);
            end
        end

        function self = setEnablingConditions(self, mode, class, inputNode, enablingCondition)
            % SELF = SETENABLINGCONDITIONS(MODE, CLASS, NODE, ENABLINGCONDITIONS)

            if isa(inputNode, 'Place')
                inputNode = self.model.getNodeIndex(inputNode.name);
                self.enablingConditions{mode}(inputNode,class) = enablingCondition;
            else
                error('Node must be a Place node.');
            end
        end

        function self = setInhibitingConditions(self, mode, class, inputNode, inhibitingCondition)
            % SELF = SETINHIBITINGCONDITIONS(MODE, CLASS, NODE, INHIBITINGCONDITIONS)

            if isa(inputNode, 'Place')
                inputNode = self.model.getNodeIndex(inputNode.name);
                self.inhibitingConditions{mode}(inputNode,class) = inhibitingCondition;
            else
                error('Node must be a Place node.');
            end
        end

        function self = setModeNames(self, mode, modeName)
            % SELF = SETMODENAMES(MODE, MODENAMES)

            self.modeNames{mode} = modeName;
        end

        function self = setNumberOfServers(self, mode, numberOfServers)
            % SELF = SETNUMBEROFSERVERS(MODE, NUMOFSERVERS)

            self.numberOfServers(mode) = numberOfServers;
        end

        function self = setTimingStrategy(self, mode, timingStrategy)
            % SELF = SETTIMINGSTRATEGY(MODE, TIMINGSTRATEGY)

            self.timingStrategies(mode) = timingStrategy;
        end

        function self = setFiringPriorities(self, mode, firingPriority)
            % SELF = SETFIRINGPRIORITIES(MODE, FIRINGPRIORITIES)

            self.firingPriorities(mode) = firingPriority;
        end

        function self = setFiringWeights(self, mode, firingWeight)
            % SELF = SETFIRINGWEIGHTS(MODE, FIRINGWEIGHTS)

            self.firingWeights(mode) = firingWeight;
        end

        function self = setFiringOutcome(self, mode, class, node, firingOutcome)
            % SELF = SETFIRINGOUTCOMES(MODE, NODE, CLASS,FIRINGOUTCOME)
            ind = self.model.getNodeIndex(node);
            self.firingOutcomes{mode}(ind,class) = firingOutcome;
        end

        function self = setDistribution(self, mode, distribution)
            self.distributions{mode} = distribution;
        end

        function self = setFiringRateDependence(self, mode, g)
            % SELF = SETFIRINGRATEDEPENDENCE(MODE, G)
            % Marking-dependent firing-rate multiplier for a timed mode.
            % G is a function handle g(m) of the input-place marking matrix m
            % (shaped like enablingConditions{mode}, nnodes x nclasses),
            % returning a positive scalar. The effective firing rate of an
            % enabled binding becomes rate_base(mode)*g(m). Empty G restores
            % the unit (marking-independent) multiplier.
            %
            % Exact only for memoryless firing: the mode must be TIMED (not
            % IMMEDIATE, which uses firingWeights) and exponentially
            % distributed. This mirrors the PS/FCFS-only restriction on
            % station load/class dependence.
            if ~isempty(g) && ~isa(g,'function_handle')
                line_error(mfilename,'Firing-rate dependence must be a function handle g(m) or empty.');
            end
            if ~isempty(g)
                if self.timingStrategies(mode) == TimingStrategy.IMMEDIATE
                    line_error('LINE:unsupported:Transition', mfilename,'Firing-rate dependence is not supported for IMMEDIATE modes; use setFiringWeights for immediate transitions.');
                end
                if ~isa(self.distributions{mode},'Exp')
                    line_error('LINE:unsupported:Distribution', mfilename,'Firing-rate dependence is supported only for exponentially distributed (memoryless) firing; set an Exp distribution on the mode first.');
                end
            end
            self.firingRateDependence{mode} = g;
        end

        function self = setFluidRate(self, mode, place, rate)
            % SELF = SETFLUIDRATE(MODE, PLACE, RATE)
            % Fluid flow of a TIMED mode into (RATE > 0) or out of (RATE < 0) the
            % fluid place PLACE, per running server: while the marking keeps k
            % servers of the mode running, the level moves at k*RATE. For a
            % single-server mode this is the classical FSPN rule "fluid flows while
            % the transition is enabled". A flow stops at the place's bounds: an
            % empty place supplies no outflow beyond its inflow, a full place
            % admits no inflow beyond its outflow. RATE = 0 removes the arc.
            ind = self.fluidPlaceIndex(place);
            if ~isnumeric(rate) || ~isscalar(rate) || ~isfinite(rate)
                line_error(mfilename, 'The fluid rate must be a finite scalar.');
            end
            self.fluidRates{mode} = Transition.setRow(self.fluidRates{mode}, ind, rate);
        end

        function self = setFluidGuard(self, mode, place, op, threshold)
            % SELF = SETFLUIDGUARD(MODE, PLACE, OP, THRESHOLD)
            % Enables MODE only while the level of the fluid place PLACE satisfies
            % LEVEL OP THRESHOLD, with OP '>=' or '<='. A mode may carry one guard
            % per fluid place; all of them must hold. An empty OP removes the guard.
            ind = self.fluidPlaceIndex(place);
            if isempty(op)
                self.fluidGuards{mode} = self.fluidGuards{mode}(self.fluidGuards{mode}(:,1) ~= ind, :);
                return
            end
            switch op
                case '>='
                    sgn = 1;
                case '<='
                    sgn = -1;
                otherwise
                    line_error(mfilename, 'The fluid guard operator must be ''>='' or ''<=''.');
            end
            if ~isnumeric(threshold) || ~isscalar(threshold) || ~isfinite(threshold) || threshold < 0
                line_error(mfilename, 'The fluid guard threshold must be a finite non-negative scalar.');
            end
            G = self.fluidGuards{mode};
            G = G(G(:,1) ~= ind, :);
            G(end+1,:) = [ind, sgn, threshold];
            self.fluidGuards{mode} = G;
        end

        function self = setFluidImpulse(self, mode, place, delta)
            % SELF = SETFLUIDIMPULSE(MODE, PLACE, DELTA)
            % Every firing of MODE moves the level of the fluid place PLACE by
            % DELTA at once (a deposit for DELTA > 0, a withdrawal for DELTA < 0).
            % The jump is truncated at the place's bounds; the firing itself is
            % never blocked. DELTA = 0 removes the impulse.
            ind = self.fluidPlaceIndex(place);
            if ~isnumeric(delta) || ~isscalar(delta) || ~isfinite(delta)
                line_error(mfilename, 'The fluid impulse must be a finite scalar.');
            end
            self.fluidImpulses{mode} = Transition.setRow(self.fluidImpulses{mode}, ind, delta);
        end

        function self = setFluidRateDependence(self, mode, place, h)
            % SELF = SETFLUIDRATEDEPENDENCE(MODE, PLACE, H)
            % Fluid-dependent firing rate of a TIMED, exponentially distributed
            % mode: its rate is multiplied by H(LEVEL), a non-negative function of
            % the level of the fluid place PLACE. Several places multiply. Empty H
            % removes the dependence on PLACE. The restriction to memoryless firing
            % is the one setFiringRateDependence carries, for the same reason.
            ind = self.fluidPlaceIndex(place);
            D = self.fluidRateDependence{mode};
            if ~isempty(D)
                D = D([D.node] ~= ind);
            end
            if ~isempty(h)
                if ~isa(h,'function_handle')
                    line_error(mfilename,'Fluid rate dependence must be a function handle h(level) or empty.');
                end
                if self.timingStrategies(mode) == TimingStrategy.IMMEDIATE
                    line_error('LINE:unsupported:Transition', mfilename,'Fluid rate dependence is not supported for IMMEDIATE modes.');
                end
                if ~isa(self.distributions{mode},'Exp')
                    line_error('LINE:unsupported:Distribution', mfilename,'Fluid rate dependence is supported only for exponentially distributed (memoryless) firing; set an Exp distribution on the mode first.');
                end
                D(end+1) = struct('node', ind, 'fun', h);
            end
            self.fluidRateDependence{mode} = D;
        end

        function self = setFluidFlowDependence(self, mode, place, phi, readPlaces)
            % SELF = SETFLUIDFLOWDEPENDENCE(MODE, PLACE, PHI)
            % SELF = SETFLUIDFLOWDEPENDENCE(MODE, PLACE, PHI, READPLACES)
            % Marking-dependent fluid flow: the flow of MODE into or out of the
            % fluid place PLACE becomes k*RATE*PHI(M), with k the running servers
            % and RATE the one set by setFluidRate. PHI is a function handle of
            % the (nnodes x nclasses) marking matrix M returning a non-negative
            % scalar, as for setFiringRateDependence. M carries the token places
            % READPLACES (a cell array of Place) and holds every other row at 0;
            % without READPLACES it carries the input places of MODE, the marking
            % setFiringRateDependence reads. Empty PHI removes the dependence.
            ind = self.fluidPlaceIndex(place);
            D = self.fluidFlowDependence{mode};
            if ~isempty(D)
                D = D([D.node] ~= ind);
            end
            if ~isempty(phi)
                if ~isa(phi,'function_handle')
                    line_error(mfilename,'Fluid flow dependence must be a function handle phi(m) or empty.');
                end
                read = zeros(1,0);
                if nargin >= 5 && ~isempty(readPlaces)
                    if ~iscell(readPlaces)
                        readPlaces = {readPlaces};
                    end
                    for i = 1:numel(readPlaces)
                        if ~isa(readPlaces{i}, 'Place')
                            line_error(mfilename, 'The places a fluid flow dependence reads must be Place nodes.');
                        end
                        read(end+1) = self.model.getNodeIndex(readPlaces{i}.name); %#ok<AGROW>
                    end
                    read = unique(read);
                end
                D(end+1) = struct('node', ind, 'fun', phi, 'read', read);
            end
            self.fluidFlowDependence{mode} = D;
        end

        function bool = hasFluidArcs(self)
            % BOOL = HASFLUIDARCS()
            % True when any mode declares a flow, guard, impulse or fluid rate
            % dependence.
            bool = false;
            for m = 1:self.getNumberOfModes
                if (numel(self.fluidRates) >= m && ~isempty(self.fluidRates{m})) || ...
                        (numel(self.fluidGuards) >= m && ~isempty(self.fluidGuards{m})) || ...
                        (numel(self.fluidImpulses) >= m && ~isempty(self.fluidImpulses{m})) || ...
                        (numel(self.fluidRateDependence) >= m && ~isempty(self.fluidRateDependence{m})) || ...
                        (numel(self.fluidFlowDependence) >= m && ~isempty(self.fluidFlowDependence{m}))
                    bool = true;
                    return
                end
            end
        end

        function nmodes = getNumberOfModes(self) 
            nmodes = length(self.modeNames);
        end

        function modes = getModes(self) 
            modes = self.modes;
        end

        function [map,mu,phi] = getServiceRates(self)
            % [PH,MU,PHI] = GETPHSERVICERATES()

            map = cell(1,self.getNumberOfModes);
            mu = cell(1,self.getNumberOfModes);
            phi = cell(1,self.getNumberOfModes);

            for r=1:self.getNumberOfModes
                switch class(self.distributions{r})
                    case {'Replayer','Trace'}
                        aph = self.distributions{r}.fitAPH;
                        map{r} = aph.getProcess();
                        mu{r} = aph.getMu;
                        phi{r} = aph.getPhi;
                    case {'Exp','Coxian','Erlang','HyperExp','Markovian','APH','MAP','MMPP'}
                        map{r} = self.distributions{r}.getProcess();
                        mu{r} = self.distributions{r}.getMu;
                        phi{r} = self.distributions{r}.getPhi;
                    case 'MMPP2'
                        map{r} = self.distributions{r}.getProcess();
                        mu{r} = self.distributions{r}.getMu;
                        phi{r} = self.distributions{r}.getPhi;
                    case {'Det','Uniform','Pareto','Gamma','Weibull','Lognormal','Expolynomial','LogLogistic'}
                        map{r} = self.distributions{r}.getProcess();
                        mu{r} = [self.distributions{r}.getRate];
                        phi{r} = [1];
                    otherwise
                        map{r}  = {[NaN],[NaN]};
                        mu{r}  = NaN;
                        phi{r}  = NaN;
                end
            end
        end
    end

    methods (Access = private)
        function ind = fluidPlaceIndex(self, place)
            % The node index of a Place argument of a fluid setter.
            if ~isa(place, 'Place')
                line_error(mfilename, 'A fluid arc must name a Place.');
            end
            ind = self.model.getNodeIndex(place.name);
        end
    end

    methods (Static, Access = private)
        function A = setRow(A, ind, val)
            % Replace the [node, value] row of IND in A, dropping it when VAL is 0.
            A = A(A(:,1) ~= ind, :);
            if val ~= 0
                A(end+1,:) = [ind, val];
            end
        end
    end
end
