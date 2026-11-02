classdef Environment < Ensemble
    % An environment model defined by a collection of network sub-models
    % coupled with an environment transition rule that selects the active
    % sub-model.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    
    properties
        env;
        envGraph;
        num_stages; % Expected number of stages (optional, for API consistency)
        proc; % Markovian representation of each stage transition
        holdTime; % holding times: a MAP cell for a Markovian stage, a struct for a semi-Markov one (see holdTimeCdf)
        kernelProb; % E x E, the probability of a kernel arc (addKernelTransition), NaN for a competing arc or none
        probEmb; % embedded jump chain of the environment
        holdMean; % mean holding time of each stage
        probEnv; % steady-stage probability of the environment
        probOrig; % probability that a request originated from phase
        resetFun; % function implementing the reset policy for queue lengths
        resetEnvRatesFun; % function implementing the reset policy for environment rates
        resetStateFun; % function implementing the reset policy for the full state-probability vector (SolverENV statevec analyzer)
        nodeFailures; % cell array of node breakdown/repair descriptors recorded by addNodeBreakdown/addNodeRepair
    end
    
    methods

        function T = findSolver(self, metric, showAll)
            % T = FINDSOLVER(METRIC, SHOWALL)
            %
            % Which solvers and solver methods can analyze this random
            % environment.
            %
            %   model.findSolver()            every runnable (solver, method) pair
            %   model.findSolver('', true)    also the refused pairs, and why
            %
            % One row per pair, with columns Solver, Method, Runnable, Class,
            % Metrics and Reason; Method is the method name to pass as a solver
            % method. FINDMETHOD and HELP are aliases.
            %
            % The only family FAMILYACCEPTSMODELCLASS admits for an
            % Environment is 'env', whose inner models are solved by the
            % family its method name names ('env.fld') or by LINE per submodel.
            %
            % See also SolverAUTO.findSolver
            if nargin < 2
                metric = '';
            end
            if nargin < 3
                showAll = false;
            end
            % The guard covers the CONSTRUCTION as well as the walk:
            % SolverAUTO probes every candidate with supports(model) as it
            % builds them, and a report must not print.
            verboseGuard = GlobalConstants.pushVerbose(VerboseLevel.SILENT); %#ok<NASGU>
            T = SolverAUTO(self, 'verbose', 0).findSolver(metric, showAll);
        end

        function T = findMethod(self, metric, showAll)
            % T = FINDMETHOD(METRIC, SHOWALL)
            % Alias of FINDSOLVER; see Environment.findSolver.
            if nargin < 2
                metric = '';
            end
            if nargin < 3
                showAll = false;
            end
            T = self.findSolver(metric, showAll);
        end

        function T = help(self, metric, showAll)
            % T = HELP(METRIC, SHOWALL)
            % Alias of FINDSOLVER; see Environment.findSolver. It shadows the
            % builtin HELP for Environment objects, deliberately; the class
            % documentation is still reached by name as `help Environment`.
            if nargin < 2
                metric = '';
            end
            if nargin < 3
                showAll = false;
            end
            T = self.findSolver(metric, showAll);
        end

        function self = Environment(name, num_stages)
            % SELF = ENVIRONMENT(NAME, NUM_STAGES)
            % NAME - Name of the environment
            % NUM_STAGES - (Optional) Expected number of stages. If provided, used for validation only.
            %              Stages can still be added/removed dynamically.
            if nargin < 2
                num_stages = 0;
            end
            self@Ensemble({});
            self.name = name;
            self.num_stages = num_stages;
            self.nodeFailures = {};
            self.envGraph = digraph();
            self.envGraph.Nodes.Model = cell(0);
            self.envGraph.Nodes.Type = cell(0);
        end
        
        function name = addStage(self, name, type, model)            
            wcfg = warning; % store warning configuration
            warning('off','MATLAB:table:RowsAddedExistingVars');
            self.envGraph = self.envGraph.addnode(name);
            warning(wcfg); % restore warning configuration
            self.envGraph.Nodes.Model{end} = model;
            self.envGraph.Nodes.Type{end} = type;
            E = height(self.envGraph.Nodes);
            if E>1
                first = self.envGraph.Nodes.Model{1};
                if isa(first, 'LayeredNetwork') && isa(model, 'LayeredNetwork')
                    % compare LQN elements, not layers: a zero-capacity stage drops the layers
                    % only its trapped reference tasks reach (SolverLN, ln_zero_capacity)
                    lsn1 = first.getStruct(); lsn = model.getStruct();
                    if lsn1.nidx ~= lsn.nidx || lsn1.tshift ~= lsn.tshift
                        line_error('LINE:input:Model', mfilename,'Unsupported feature. Random environment stages must map to layered networks with the same hosts, tasks, entries and activities.');
                    end
                elseif first.getNumberOfStatefulNodes ~= model.getNumberOfStatefulNodes
                    line_error('LINE:input:Model', mfilename,'Unsupported feature. Random environment stages must map to networks with identical number of stateful nodes.');
                end
            end
            for e=E
                for h=1:E
                    self.env{e,h} = Disabled.getInstance();
                    self.env{h,e} = Disabled.getInstance();
                    self.kernelProb(e,h) = NaN;
                    self.kernelProb(h,e) = NaN;
                    % identity resets, so a stage with no outgoing arc (an
                    % absorbing one) still has a row of them
                    self.resetFun{e,h} = @(q) q;
                    self.resetFun{h,e} = @(q) q;
                    self.resetEnvRatesFun{e,h} = @(originalDist, QExit, UExit, TExit) originalDist;
                    self.resetEnvRatesFun{h,e} = @(originalDist, QExit, UExit, TExit) originalDist;
                end
            end
            self.ensemble{E} = model;
        end
        
        function self = addTransition(self, fromName, toName, distrib, resetFun, resetEnvRatesFun, resetStateFun)
           % A COMPETING arc: DISTRIB is a latent clock started on entry to the
           % stage, and the first of the stage's clocks to ring picks the
           % destination. Any law is accepted; a non-Markovian one makes the
           % environment semi-Markov, which only SolverENV method 'smp' solves.
           self.envGraph = self.envGraph.addedge(fromName, toName);
           e = self.envGraph.findnode(fromName);
           h = self.envGraph.findnode(toName);
           self.env{e,h} = distrib;
           self.kernelProb(e,h) = NaN;
           if nargin<5 %~exist('resetFun','var')
                self.resetFun{e,h} = @(q) q;
           else
                self.resetFun{e,h} = resetFun;
           end
           if nargin<6 %~exist('resetEnvRatesFun','var')
                self.resetEnvRatesFun{e,h} = @(originalDist, QExit, UExit, TExit) originalDist;
           else
                self.resetEnvRatesFun{e,h} = resetEnvRatesFun;
           end
           if nargin<7 %~exist('resetStateFun','var')
                self.resetStateFun{e,h} = @(pi) pi; % identity: carry the exit distribution unchanged
           else
                self.resetStateFun{e,h} = resetStateFun;
           end
        end
        
        function self = addKernelTransition(self, fromName, toName, prob, distrib, varargin)
            % SELF = ADDKERNELTRANSITION(FROMNAME, TONAME, PROB, DISTRIB, RESETFUN, RESETENVRATESFUN, RESETSTATEFUN)
            %
            % A KERNEL arc of the semi-Markov kernel Q(e,h,t) = PROB * DISTRIB(t):
            % on entry to FROMNAME the next stage is TONAME with probability
            % PROB, and the sojourn is then distributed as DISTRIB. This is the
            % sojourn-time parameterization (Approach I of Asanjarani et al.),
            % beside addTransition's competing clocks (Approach II). A stage's
            % arcs must be all kernel or all competing, and the PROBs of a
            % kernel stage must sum to one. Only SolverENV method 'smp' solves
            % an environment with kernel arcs. The optional reset functions are
            % those of addTransition.
            if ~(isnumeric(prob) && isscalar(prob) && prob > 0 && prob <= 1)
                line_error(mfilename, 'The probability of a kernel transition must be a scalar in (0,1].');
            end
            self.addTransition(fromName, toName, distrib, varargin{:});
            e = self.envGraph.findnode(fromName);
            h = self.envGraph.findnode(toName);
            self.kernelProb(e,h) = prob;
        end

        function bool = isKernelStage(self, e)
            % BOOL = ISKERNELSTAGE(E) True if stage E's arcs are kernel arcs.
            bool = ~isempty(self.kernelProb) && e <= size(self.kernelProb,1) ...
                && any(~isnan(self.kernelProb(e,:)));
        end

        function bool = isSemiMarkovStage(self, e)
            % BOOL = ISSEMIMARKOVSTAGE(E)
            % True if stage E's holding time has no Markovian (MAP) form: it has
            % kernel arcs, or a competing arc whose law is not Markovian.
            bool = self.isKernelStage(e);
            if bool
                return
            end
            for h = 1:size(self.env, 2)
                arc = self.env{e,h};
                if ~isempty(arc) && ~isa(arc, 'Disabled') && ~isa(arc, 'Markovian')
                    bool = true;
                    return
                end
            end
        end

        function bool = isAbsorbingStage(self, e)
            % BOOL = ISABSORBINGSTAGE(E)
            % True if stage E has no outgoing transition: once entered, the
            % environment stays there, with infinite holding time.
            bool = ~self.isKernelStage(e);
            for h = setdiff(1:size(self.env, 2), e)
                arc = self.env{e,h};
                if bool && ~isempty(arc) && ~isa(arc, 'Disabled')
                    bool = false;
                end
            end
        end

        function bool = isSemiMarkov(self)
            % BOOL = ISSEMIMARKOV() True if any stage is semi-Markov.
            bool = false;
            for e = 1:size(self.env, 1)
                if self.isSemiMarkovStage(e)
                    bool = true;
                    return
                end
            end
        end

        function [arcs, probs] = getStageArcs(self, e)
            % [ARCS, PROBS] = GETSTAGEARCS(E)
            % The transitions out of stage E in the form SMP_STAGE_CIF takes:
            % ARCS{h} is the law of E->h or [] where there is none, and PROBS is
            % empty for competing arcs or the kernel probabilities.
            E = size(self.env, 2);
            arcs = cell(1, E);
            for h = 1:E
                arc = self.env{e,h};
                if h ~= e && ~isempty(arc) && ~isa(arc, 'Disabled')
                    arcs{h} = arc;
                end
            end
            probs = [];
            if self.isKernelStage(e)
                probs = zeros(1, E);
                for h = 1:E
                    if ~isempty(arcs{h})
                        if isnan(self.kernelProb(e,h))
                            line_error(mfilename, sprintf(['Stage %d mixes kernel and competing transitions ' ...
                                '(the one to stage %d was added by addTransition). Declare all of a ' ...
                                'stage''s transitions with addKernelTransition, or none.'], e, h));
                        end
                        probs(h) = self.kernelProb(e,h);
                    elseif ~isnan(self.kernelProb(e,h))
                        line_error(mfilename, sprintf('The kernel transition %d->%d has no law.', e, h));
                    end
                end
                if abs(sum(probs) - 1) > 1e-8
                    line_error(mfilename, sprintf(['The kernel probabilities out of stage %d sum to %.12g, ' ...
                        'not 1.'], e, sum(probs)));
                end
            end
        end

        function init(self)
            E = height(self.envGraph.Nodes);
            T = height(self.envGraph.Edges);
            Pemb = zeros(E);
            if isempty(self.kernelProb) || any(size(self.kernelProb) < [E E])
                kp = NaN(E);
                if ~isempty(self.kernelProb)
                    kp(1:size(self.kernelProb,1), 1:size(self.kernelProb,2)) = self.kernelProb;
                end
                self.kernelProb = kp;
            end

            for t=1:T
                e = self.envGraph.findnode(self.envGraph.Edges.EndNodes{t,1});
                h = self.envGraph.findnode(self.envGraph.Edges.EndNodes{t,2});
                self.envGraph.Edges.Distribution{t} = self.env{e,h};
            end
            
            % analyse holding times
            emmap = cell(E,1);
            for e=1:E
                emmap{e} = cell(1,E);
            end
            self.holdTime = {};
            self.holdMean = zeros(1,E);
            for e=1:E
                if self.isAbsorbingStage(e)
                    % No exit: the stage is never left, so it has no jump law
                    % and an infinite mean holding time (lambda(e) = 0 below).
                    self.holdTime{e} = {0, 0};
                    self.holdMean(e) = Inf;
                    emmap{e} = {};
                    continue
                end
                if self.isSemiMarkovStage(e)
                    % No MAP form: the embedded jump probabilities and the mean
                    % holding time come from quadrature on the arc CDFs, and
                    % holdTime{e} keeps the arcs so holdTimeCdf can evaluate the law.
                    [arcs, probs] = self.getStageArcs(e);
                    [Pemb(e,:), self.holdMean(e)] = smp_stage_quad(arcs, probs);
                    self.holdTime{e} = struct('arcs', {arcs}, 'probs', probs, 'mean', self.holdMean(e));
                    emmap{e} = {};
                    continue
                end
                for h=1:E
                    if isa(self.env{e,h},'Disabled')
                        emmap{e}{h} = {0,0}; % multiclass MMAP representation
                    else
                        emmap{e}{h} = self.env{e,h}.getProcess; % multiclass MMAP representation
                    end
                    for j = 1:E
                        if j == h
                            emmap{e}{h}{2+j} = emmap{e}{h}{2};
                        else
                            emmap{e}{h}{2+j} = 0 * emmap{e}{h}{2};
                        end
                    end
                end
                self.holdTime{e} = emmap{e}{e};
                for h=setdiff(1:E,e)
                    self.holdTime{e}{1} = krons(self.holdTime{e}{1},emmap{e}{h}{1});
                    for j = 2:(E+2)
                        self.holdTime{e}{j} = krons(self.holdTime{e}{j},emmap{e}{h}{j});
                        completion_rates = self.holdTime{e}{j}*ones(length(self.holdTime{e}{j}),1);
                        self.holdTime{e}{j} = 0*self.holdTime{e}{j};
                        self.holdTime{e}{j}(:,1) = completion_rates;
                    end
                    self.holdTime{e} = mmap_normalize(self.holdTime{e});
                end
                count_lambda = mmap_count_lambda(self.holdTime{e}); % completiom rates for the different transitions
                Pemb(e,:) = count_lambda/sum(count_lambda);
                self.holdMean(e) = map_mean(self.holdTime{e});
            end
            self.proc = emmap;
            self.probEmb = Pemb;
            
            %
            lambda = zeros(1,E);
            A = zeros(E); I=eye(E);
            for e=1:E
                lambda(e) = 1/self.holdMean(e);
                for h=1:E
                    A(e,h) = -lambda(e)*(I(e,h)-Pemb(e,h));
                end
            end
            
            if all(lambda>0)
                penv = ctmc_solve_reducible(A);
                self.probEnv = penv;
                self.probOrig = zeros(E);
                for e = 1:E
                    for h = 1:E
                        self.probOrig(h,e) = penv(h) * lambda(h) * Pemb(h,e);
                    end
                    if penv(e) > 0
                        self.probOrig(:,e) = self.probOrig(:,e) / sum(self.probOrig(:,e));
                    end
                end
            else
                % An absorbing environment has no single steady state: its limit
                % depends on the initial stage, so it is left to the solver
                % (SolverENV method 'occupation').
                self.probEnv = [];
                self.probOrig = [];
            end
        end
        
        function env = getEnv(self)
            env = self.env;
        end
        
        function self = setEnv(self, env)
            self.envGraph = env;
        end
        
        function self = setStageName(self, stageId, name)
            self.stageNames{stageId} = name;
        end
                
        function self = setStageType(self, stageId, stageCategory)                      
            if ischar(stageCategory)
                self.stageTypes(stageId) = categorical(stageCategory);
            elseif iscategorical(stageCategory)
                self.stageTypes(stageId) = stageCategory;
            else
                line_error(mfilename,'Stage type must be of type categorical, e.g., categorical("My Semantics").');
            end
        end
        
        function ET = getStageTable(self)
            E = height(self.envGraph.Nodes);
            Stage = [];
            HoldT = {};
            type = categorical([]);
            if isempty(self.probEnv)
                self.init;
            end
            for e=1:E
                Stage(e,1) = e;
                type(e,1) = self.envGraph.Nodes.Type{e};
            end
            Prob = self.probEnv(:);
            Name = categorical(self.envGraph.Nodes.Name(:));
            Model = self.ensemble(:);
            for e=1:E
                HoldT{e,1} = self.holdTime{e};
            end
            Type = type;
            ET = Table(Stage, Name, Type, Prob, HoldT, Model);
        end

        function ET = getStageT(self)
            % GETSTAGET Short alias for getStageTable
            ET = self.getStageTable();
        end

        function RT = getReliabilityTable(self)
            % RT = GETRELIABILITYTABLE()
            % Compute system-wide reliability metrics (MTTF, MTTR, MTBF, Availability)
            %
            % Returns:
            %   RT - Table with columns: Metric, Value, Unit, Description
            %
            % Example:
            %   env = Environment('ServerEnv');
            %   env.addNodeFailureRepair(model, 'Server', Exp(0.1), Exp(1.0), Exp(0.5));
            %   env.init();
            %   reliabilityTable = env.getReliabilityTable();

            % Step 1: Initialize and validate
            if isempty(self.probEnv)
                self.init();
            end

            E = height(self.envGraph.Nodes);
            if E == 0
                line_error(mfilename, 'Environment has no stages. Add stages before computing reliability metrics.');
            end

            % Step 2: Identify stage types
            stageNames = self.envGraph.Nodes.Name;
            upIdx = find(strcmp(stageNames, 'UP'));

            if isempty(upIdx)
                line_error(mfilename, 'No UP stage found. Use addNodeBreakdown/addNodeRepair to configure breakdown/repair transitions.');
            end

            % Find all DOWN stages
            downIdx = find(startsWith(stageNames, 'DOWN_'));

            if isempty(downIdx)
                line_error(mfilename, 'No DOWN stages found. Use addNodeBreakdown/addNodeRepair to configure breakdown/repair transitions.');
            end

            % Step 3: Extract breakdown rates (UP -> DOWN_*)
            breakdownRates = [];
            for h = downIdx'
                if ~isa(self.env{upIdx, h}, 'Disabled')
                    lambda_h = 1 / self.env{upIdx, h}.getMean();
                    breakdownRates(end+1) = lambda_h;
                end
            end

            if isempty(breakdownRates)
                line_error(mfilename, 'No breakdown transitions found (UP -> DOWN_*).');
            end

            % Total failure rate (competing risks)
            lambda_total = sum(breakdownRates);
            MTTF = 1 / lambda_total;
            if self.isSemiMarkovStage(upIdx)
                % no rates to add: the time to failure is the UP holding time
                MTTF = self.holdMean(upIdx);
            end

            % Step 4: Extract repair rates (DOWN_* -> UP)
            repairRates = [];
            downProbs = [];

            for e = downIdx'
                if ~isa(self.env{e, upIdx}, 'Disabled')
                    mu_e = 1 / self.env{e, upIdx}.getMean();
                    if self.isSemiMarkovStage(e)
                        mu_e = 1 / self.holdMean(e);
                    end
                    repairRates(end+1) = mu_e;
                    downProbs(end+1) = self.probEnv(e);
                end
            end

            if isempty(repairRates)
                line_error(mfilename, 'No repair transitions found (DOWN_* -> UP).');
            end

            % Normalize probabilities over DOWN states only
            totalDownProb = sum(downProbs);
            if totalDownProb > 0
                downProbsNorm = downProbs / totalDownProb;
                % Weighted average repair time
                MTTR = sum(downProbsNorm ./ repairRates);
            else
                % Fallback: simple average if no steady-state probability
                MTTR = mean(1 ./ repairRates);
            end

            % Step 5: Compute derived metrics
            MTBF = MTTF + MTTR;

            % Availability from steady-state probabilities
            availUp = self.probEnv(upIdx);
            availDown = sum(self.probEnv(downIdx));
            Availability = availUp / (availUp + availDown);

            % Step 6: Create output table
            Metric = categorical({'MTTF'; 'MTTR'; 'MTBF'; 'Availability'});
            Value = [MTTF; MTTR; MTBF; Availability];
            Unit = categorical({'time units'; 'time units'; 'time units'; 'probability'});
            Description = categorical({
                'Mean time to failure (UP -> DOWN)';
                'Mean time to repair (DOWN -> UP)';
                'Mean time between failures (MTTF + MTTR)';
                'Steady-state probability of UP state'
            });

            RT = Table(Metric, Value, Unit, Description);
        end

        function RT = relT(self)
            % RELT Short alias for getReliabilityTable
            RT = self.getReliabilityTable();
        end

        function RT = getRelT(self)
            % GETRELT Short alias for getReliabilityTable
            RT = self.getReliabilityTable();
        end

        function RT = relTable(self)
            % RELTABLE Short alias for getReliabilityTable
            RT = self.getReliabilityTable();
        end

        function RT = getRelTable(self)
            % GETRELTABLE Short alias for getReliabilityTable
            RT = self.getReliabilityTable();
        end

        function printStageTable(self)
            % PRINTSTAGETABLE Print a formatted table showing all stages, their properties, and transitions
            %
            % Displays stage names, types, associated networks, and transition rates.
            %
            % Example:
            %   env = Environment('MyEnv');
            %   env.addStage('UP', 'operational', model1);
            %   env.addStage('DOWN', 'failed', model2);
            %   env.addTransition('UP', 'DOWN', Exp(0.1));
            %   env.printStageTable();

            E = height(self.envGraph.Nodes);
            fprintf('Stage Table:\n');
            fprintf('============\n');

            for e = 1:E
                stageName = self.envGraph.Nodes.Name{e};
                stageType = self.envGraph.Nodes.Type{e};
                model = self.envGraph.Nodes.Model{e};

                fprintf('Stage %d: %s (Type: %s)\n', e, stageName, stageType);
                if ~isempty(model)
                    fprintf('  - Network: %s\n', model.getName());
                    fprintf('  - Nodes: %d\n', model.getNumberOfNodes());
                    fprintf('  - Classes: %d\n', model.getNumberOfClasses());
                end
            end

            % Print transitions
            T = height(self.envGraph.Edges);
            if T > 0
                fprintf('\nTransitions:\n');
                for t = 1:T
                    fromName = self.envGraph.Edges.EndNodes{t, 1};
                    toName = self.envGraph.Edges.EndNodes{t, 2};
                    e = self.envGraph.findnode(fromName);
                    h = self.envGraph.findnode(toName);
                    if ~isa(self.env{e, h}, 'Disabled')
                        rate = 1 / self.env{e, h}.getMean();
                        if self.isKernelStage(e)
                            fprintf('  %s -> %s: prob = %.4f, sojourn %s, mean = %.4f\n', fromName, toName, ...
                                self.kernelProb(e, h), class(self.env{e, h}), 1 / rate);
                        else
                            fprintf('  %s -> %s: rate = %.4f\n', fromName, toName, rate);
                        end
                    end
                end
            end
        end

        function self = addNodeBreakdown(self, baseModel, nodeOrName, breakdownDist, downServiceDist, varargin)
            % SELF = ADDNODEBREAKDOWN(BASEMODEL, NODEORNAME, BREAKDOWNDIST, DOWNSERVICEDIST, RESETFUN)
            % Adds UP and DOWN stages for a node that can break down and repair
            %
            % Parameters:
            %   baseModel - The base network model with normal (UP) service rates
            %   nodeOrName - Node object or name of the node that can break down
            %   breakdownDist - Distribution for time until breakdown (UP->DOWN transition)
            %   downServiceDist - Service distribution when the node is down
            %   resetFun - (Optional) Reset policy for queue lengths on breakdown.
            %              Either a function handle @(q) -> q, or one of the named
            %              policies 'keep' (identity) and 'clear' (empty the queues).
            %              Default: 'keep'. Only named policies are serializable.
            %
            % Example:
            %   model = Network('MyNetwork');
            %   queue = Queue(model, 'Server1', SchedStrategy.FCFS);
            %   class = ClosedClass(model, 'Jobs', 10, queue, 0);
            %   queue.setService(class, Exp(2)); % UP service rate
            %
            %   env = Environment('ServerEnv');
            %   env.addNodeBreakdown(model, 'Server1', Exp(0.1), Exp(0.5));
            %   % Or using node object:
            %   env.addNodeBreakdown(model, queue, Exp(0.1), Exp(0.5));

            % Extract node name if a Node object is passed
            if isa(nodeOrName, 'Node')
                nodeName = nodeOrName.name;
            else
                nodeName = nodeOrName;
            end

            if nargin < 6
                resetSpec = 'keep';
            else
                resetSpec = varargin{1};
            end
            [resetFun, resetName] = Environment.resolveResetPolicy(resetSpec);

            % Create UP stage (if this is the first call)
            if height(self.envGraph.Nodes) == 0
                upModel = baseModel.copy();
                self.addStage('UP', 'operational', upModel);
            end

            % Create DOWN stage with modified service rate for the specified node
            downModel = baseModel.copy();
            nodes = downModel.getNodes();
            nodeIdx = [];
            for i = 1:length(nodes)
                if strcmp(nodes{i}.name, nodeName)
                    nodeIdx = i;
                    break;
                end
            end

            if isempty(nodeIdx)
                line_error(mfilename, sprintf('Node "%s" not found in the base model.', nodeName));
            end

            % Update service distribution for the down node
            classes = downModel.getClasses();
            for c = 1:length(classes)
                nodes{nodeIdx}.setService(classes{c}, downServiceDist);
            end

            % Add DOWN stage
            downStageName = sprintf('DOWN_%s', nodeName);
            self.addStage(downStageName, 'failed', downModel);

            % Add breakdown transition (UP -> DOWN)
            self.addTransition('UP', downStageName, breakdownDist, resetFun);

            % Record the descriptor so that the breakdown can be serialized
            % declaratively (linemodel_save "nodeFailures"). The expanded
            % stages/transitions carry the structure, but the reset policy is a
            % function and is only recoverable from this record.
            nf = struct();
            nf.node = nodeName;
            nf.breakdown = breakdownDist;
            nf.downService = downServiceDist;
            nf.repair = [];
            nf.breakdownResetPolicy = resetName;
            nf.repairResetPolicy = '';
            self.nodeFailures{end+1} = nf;
        end

        function self = addNodeRepair(self, nodeOrName, repairDist, varargin)
            % SELF = ADDNODEREPAIR(NODEORNAME, REPAIRDIST, RESETFUN)
            % Adds repair transition from DOWN to UP stage for a previously added breakdown
            %
            % Parameters:
            %   nodeOrName - Node object or name of the node that can be repaired
            %   repairDist - Distribution for repair time (DOWN->UP transition)
            %   resetFun - (Optional) Reset policy for queue lengths on repair.
            %              Either a function handle @(q) -> q, or one of the named
            %              policies 'keep' (identity) and 'clear' (empty the queues).
            %              Default: 'keep'. Only named policies are serializable.
            %
            % Example:
            %   env.addNodeRepair('Server1', Exp(1.0));
            %   % Or using node object:
            %   env.addNodeRepair(queue, Exp(1.0));

            % Extract node name if a Node object is passed
            if isa(nodeOrName, 'Node')
                nodeName = nodeOrName.name;
            else
                nodeName = nodeOrName;
            end

            if nargin < 4
                resetSpec = 'keep';
            else
                resetSpec = varargin{1};
            end
            [resetFun, resetName] = Environment.resolveResetPolicy(resetSpec);

            downStageName = sprintf('DOWN_%s', nodeName);

            % Verify DOWN stage exists
            if isempty(self.envGraph.findnode(downStageName))
                line_error(mfilename, sprintf('DOWN stage for node "%s" not found. Call addNodeBreakdown first.', nodeName));
            end

            % Add repair transition (DOWN -> UP)
            self.addTransition(downStageName, 'UP', repairDist, resetFun);

            % Complete the descriptor recorded by addNodeBreakdown.
            idx = self.findNodeFailure(nodeName);
            if idx > 0
                self.nodeFailures{idx}.repair = repairDist;
                self.nodeFailures{idx}.repairResetPolicy = resetName;
            end
        end

        function self = registerNodeFailure(self, nodeName, breakdownDist, repairDist, downServiceDist, breakdownPolicy, repairPolicy)
            % SELF = REGISTERNODEFAILURE(NODENAME, BREAKDOWNDIST, REPAIRDIST, DOWNSERVICEDIST, BREAKDOWNPOLICY, REPAIRPOLICY)
            % Attach a node breakdown/repair descriptor to stages that already exist.
            %
            % This is the counterpart of addNodeBreakdown/addNodeRepair for the case
            % where the UP and DOWN_<node> stages and their transitions have already
            % been built (for instance by linemodel_load reading the expanded
            % stages/transitions form). It records the descriptor and applies the
            % queue-length reset policies, which the expanded form cannot carry.
            downStageName = sprintf('DOWN_%s', nodeName);
            upIdx = self.envGraph.findnode('UP');
            downIdx = self.envGraph.findnode(downStageName);
            if isempty(upIdx) || upIdx == 0
                line_error(mfilename, sprintf(['Cannot register a node failure on "%s": no UP stage is ' ...
                    'defined in this environment.'], nodeName));
            end
            if isempty(downIdx) || downIdx == 0
                line_error(mfilename, sprintf(['Cannot register a node failure on "%s": no "%s" stage is ' ...
                    'defined in this environment.'], nodeName, downStageName));
            end

            [breakdownFun, breakdownName] = Environment.resolveResetPolicy(breakdownPolicy);
            self.resetFun{upIdx, downIdx} = breakdownFun;
            repairName = '';
            if ~isempty(repairDist)
                [repairFun, repairName] = Environment.resolveResetPolicy(repairPolicy);
                self.resetFun{downIdx, upIdx} = repairFun;
            end

            nf = struct();
            nf.node = nodeName;
            nf.breakdown = breakdownDist;
            nf.downService = downServiceDist;
            nf.repair = repairDist;
            nf.breakdownResetPolicy = breakdownName;
            nf.repairResetPolicy = repairName;
            idx = self.findNodeFailure(nodeName);
            if idx > 0
                self.nodeFailures{idx} = nf;
            else
                self.nodeFailures{end+1} = nf;
            end
        end

        function idx = findNodeFailure(self, nodeName)
            % IDX = FINDNODEFAILURE(NODENAME)
            % Index of the node-failure descriptor for NODENAME, or 0 if absent.
            idx = 0;
            for i = 1:length(self.nodeFailures)
                if strcmp(self.nodeFailures{i}.node, nodeName)
                    idx = i;
                    return;
                end
            end
        end

        function self = addNodeFailureRepair(self, baseModel, nodeOrName, breakdownDist, repairDist, downServiceDist, varargin)
            % SELF = ADDNODEFAILUREREPAIR(BASEMODEL, NODEORNAME, BREAKDOWNDIST, REPAIRDIST, DOWNSERVICEDIST, RESETBREAKDOWN, RESETREPAIR)
            % Convenience method to add both breakdown and repair for a node
            %
            % Parameters:
            %   baseModel - The base network model with normal (UP) service rates
            %   nodeOrName - Node object or name of the node that can break down and repair
            %   breakdownDist - Distribution for time until breakdown
            %   repairDist - Distribution for repair time
            %   downServiceDist - Service distribution when the node is down
            %   resetBreakdown - (Optional) Reset function for breakdown transition
            %   resetRepair - (Optional) Reset function for repair transition
            %
            % Example:
            %   env = Environment('ServerEnv');
            %   env.addNodeFailureRepair(model, 'Server1', Exp(0.1), Exp(1.0), Exp(0.5));
            %   % Or using node object:
            %   env.addNodeFailureRepair(model, queue, Exp(0.1), Exp(1.0), Exp(0.5));

            % Extract node name if a Node object is passed
            if isa(nodeOrName, 'Node')
                nodeName = nodeOrName.name;
            else
                nodeName = nodeOrName;
            end

            resetBreakdown = 'keep';
            resetRepair = 'keep';

            if nargin >= 7
                resetBreakdown = varargin{1};
            end
            if nargin >= 8
                resetRepair = varargin{2};
            end

            self.addNodeBreakdown(baseModel, nodeName, breakdownDist, downServiceDist, resetBreakdown);
            self.addNodeRepair(nodeName, repairDist, resetRepair);
        end

        function self = setBreakdownResetPolicy(self, nodeOrName, resetFun)
            % SELF = SETBREAKDOWNRESETPOLICY(NODEORNAME, RESETFUN)
            % Update the reset policy for breakdown transitions (UP -> DOWN) of a node
            %
            % Parameters:
            %   nodeOrName - Node object or name of the node
            %   resetFun - Reset policy for queue lengths on breakdown. Either a
            %              function handle, or one of the named policies 'keep'
            %              (identity) and 'clear' (empty the queues). Only named
            %              policies are serializable.
            %              Example: @(q) 0*q to clear queues, @(q) q to keep jobs
            %
            % Example:
            %   env.setBreakdownResetPolicy('Server1', @(q) 0*q);
            %   % Or using node object:
            %   env.setBreakdownResetPolicy(queue, 'clear');

            % Extract node name if a Node object is passed
            if isa(nodeOrName, 'Node')
                nodeName = nodeOrName.name;
            else
                nodeName = nodeOrName;
            end

            [resetFun, resetName] = Environment.resolveResetPolicy(resetFun);
            downStageName = sprintf('DOWN_%s', nodeName);

            % Find UP and DOWN stage indices
            upIdx = self.envGraph.findnode('UP');
            downIdx = self.envGraph.findnode(downStageName);

            if isempty(upIdx) || upIdx == 0
                line_error(mfilename, 'UP stage not found. Call addNodeBreakdown first.');
            end
            if isempty(downIdx) || downIdx == 0
                line_error(mfilename, sprintf('DOWN stage for node "%s" not found. Call addNodeBreakdown first.', nodeName));
            end

            % Update the reset function for the breakdown transition (UP -> DOWN)
            self.resetFun{upIdx, downIdx} = resetFun;
            idx = self.findNodeFailure(nodeName);
            if idx > 0
                self.nodeFailures{idx}.breakdownResetPolicy = resetName;
            end
        end

        function self = setRepairResetPolicy(self, nodeOrName, resetFun)
            % SELF = SETREPAIRRESETPOLICY(NODEORNAME, RESETFUN)
            % Update the reset policy for repair transitions (DOWN -> UP) of a node
            %
            % Parameters:
            %   nodeOrName - Node object or name of the node
            %   resetFun - Reset policy for queue lengths on repair. Either a
            %              function handle, or one of the named policies 'keep'
            %              (identity) and 'clear' (empty the queues). Only named
            %              policies are serializable.
            %              Example: @(q) q to keep jobs, @(q) 0*q to clear queues
            %
            % Example:
            %   env.setRepairResetPolicy('Server1', @(q) q);
            %   % Or using node object:
            %   env.setRepairResetPolicy(queue, 'keep');

            % Extract node name if a Node object is passed
            if isa(nodeOrName, 'Node')
                nodeName = nodeOrName.name;
            else
                nodeName = nodeOrName;
            end

            [resetFun, resetName] = Environment.resolveResetPolicy(resetFun);
            downStageName = sprintf('DOWN_%s', nodeName);

            % Find UP and DOWN stage indices
            upIdx = self.envGraph.findnode('UP');
            downIdx = self.envGraph.findnode(downStageName);

            if isempty(upIdx) || upIdx == 0
                line_error(mfilename, 'UP stage not found. Call addNodeBreakdown first.');
            end
            if isempty(downIdx) || downIdx == 0
                line_error(mfilename, sprintf('DOWN stage for node "%s" not found. Call addNodeBreakdown first.', nodeName));
            end

            % Update the reset function for the repair transition (DOWN -> UP)
            self.resetFun{downIdx, upIdx} = resetFun;
            idx = self.findNodeFailure(nodeName);
            if idx > 0
                self.nodeFailures{idx}.repairResetPolicy = resetName;
            end
        end
    end

    methods (Static)
        function [resetFun, resetName] = resolveResetPolicy(spec)
            % [RESETFUN, RESETNAME] = RESOLVERESETPOLICY(SPEC)
            % Resolve a queue-length reset policy given either a named policy or a
            % function handle.
            %
            % Named policies (the only serializable ones):
            %   'keep'  - carry the queue lengths across the transition, @(q) q
            %   'clear' - empty the queues on the transition, @(q) 0*q
            %
            % A function handle is returned unchanged and reported as 'custom':
            % an arbitrary reset function cannot be reproduced from JSON.
            if ischar(spec) || isstring(spec)
                switch lower(char(spec))
                    case 'keep'
                        resetFun = @(q) q;
                        resetName = 'keep';
                    case 'clear'
                        resetFun = @(q) 0*q;
                        resetName = 'clear';
                    otherwise
                        line_error(mfilename, sprintf(['Unknown reset policy "%s". Use ''keep'', ''clear'', ' ...
                            'or a function handle @(q) -> q.'], char(spec)));
                end
            elseif isa(spec, 'function_handle')
                resetFun = spec;
                resetName = 'custom';
            else
                line_error(mfilename, ['Reset policy must be a function handle @(q) -> q, or one of the ' ...
                    'named policies ''keep'' and ''clear''.']);
            end
        end

        function F = holdTimeCdf(H, t)
            % F = HOLDTIMECDF(H, T)  CDF of the holding-time law H = holdTime{e} at T.
            % H is a MAP cell for a Markovian stage and a struct carrying the
            % stage's arcs for a semi-Markov one (Environment.init).
            if iscell(H)
                F = map_cdf(H, t);
            else
                [~, F] = smp_stage_cif(H.arcs, H.probs, t); % a row, as map_cdf returns
            end
        end

        function m = holdTimeMean(H)
            % M = HOLDTIMEMEAN(H)  Mean of the holding-time law H = holdTime{e}.
            if iscell(H)
                m = map_mean(H);
            else
                m = H.mean;
            end
        end
    end
end
