classdef SolverSSA < NetworkSolver
    % Stochastic Simulation Analysis solver
    %
    % Implements discrete-event stochastic simulation for queueing network analysis.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    properties (Hidden)
        % Last serial trajectory and the key it was simulated under, shared by
        % getProb*, sampleSys and sampleSysAggr; see trajectory.m.
        trajCache = [];
    end

    methods (Access = protected)
        AvgTable = getCompositionAvgTable(self);
        assertNetworkQuery(self, caller);
    end

    methods (Hidden)
        [tranSysState, tranSync, startTag, preemptTag] = trajectory(self, options);
    end

    methods
        function self = SolverSSA(model,varargin)
            % SOLVERSSA Create an SSA solver instance
            %
            % @brief Creates a Stochastic Simulation Analysis solver
            % @param model Network model to be analyzed via simulation
            % @param varargin Optional parameters (method, samples, seed, etc.)
            % @return self SolverSSA instance configured for simulation

            % An auxiliary solver passed as first optional argument requests a
            % warm start: its steady-state solution decides the initial state
            % of the simulated trajectory (see NetworkSolver.initFromSolver).
            initSolver = [];
            if ~isempty(varargin) && isa(varargin{1}, 'NetworkSolver')
                initSolver = varargin{1};
                varargin(1) = [];
            end
            self@NetworkSolver(model, mfilename);
            self.setOptions(Solver.parseOptions(varargin, self.defaultOptions));
            if isa(model, 'Composition')
                % A LAL composition is simulated in MATLAB by lal_ssa_simulate.
                if ~isempty(initSolver)
                    line_error('LINE:unsupported:Option', mfilename, 'LAL SSA does not support solver warm starts.');
                end
                return
            end
            self.setLang();
            if ~isempty(initSolver)
                self.initFromSolver(initSolver);
            end
        end
        
        function sn = getStruct(self)
            % QN = GETSTRUCT()
            
            % Get data structure summarizing the model
            if isa(self.model, 'Composition')
                sn = self.model.getStruct();
                return
            end
            sn = self.model.getStruct(true);
        end

        function reset(self)
            % RESET()
            % Dispose previously stored results and the cached trajectory
            reset@NetworkSolver(self);
            self.trajCache = [];
        end

        [runtime, tranSysState, tranSync] = run(self, options);
        Prob = getProb(self, node, state);
        ProbAggr = getProbAggr(self, node, state);
        ProbSys = getProbSys(self);
        ProbSysAggr = getProbSysAggr(self);
        tranNodeState = sample(self, node, numEvents, markActivePassive);
        tranNodeStateAggr = sampleAggr(self, node, numEvents, markActivePassive);
        tranSysStateAggr = sampleSysAggr(self, numEvents, markActivePassive);
        tranSysState = sampleSys(self, numEvents, markActivePassive);

        function [allMethods] = listValidMethods(self)
            % allMethods = LISTVALIDMETHODS()
            % List valid methods for this solver
            % The names and their order are this solver's row of the method
            % registry (doc/line-methods.json, lineMethodRegistry).
            allMethods = lineMethodRegistry('SSA');
        end

        function bool = isStochasticMethod(self, method) %#ok<INUSD>
            % BOOL = ISSTOCHASTICMETHOD(METHOD)
            % All SSA methods are stochastic simulation.
            bool = true;
        end

        function featSupported = getMethodFeatureSet(self, method) %#ok<INUSD>
            % Every SSA method shares the solver envelope: the serial and the
            % NRM engines differ in what they PREFER, not in what the solver
            % answers, because the explicit 'nrm' arm falls back to the serial
            % engine for everything but a discipline without a reaction form,
            % and that one rule is structural (SSA_NRM_REFUSAL). Defining this
            % is what lets NetworkSolver.supportsModelMethod NAME the offending
            % features: with no method feature set it falls back to the coarse
            % supports(model), whose reason is empty.
            if ~isa(self.model, 'Network')
                featSupported = [];
                return;
            end
            featSupported = SolverSSA.getFeatureSet();
            if any(strcmpi(method, {'mlmc','ssa.mlmc'}))
                featSupported=ssa_mlmc_feature_set();
            elseif any(strcmpi(method, {'tstep','ssa.tstep'}))
                featSupported=ssa_tstep_feature_set();
            end
        end

        function [bool, reason] = supportsModelMethod(self, method)
            % The fork-join model class, which EVERY SSA method has to clear.
            %
            % RUNANALYZER tag-augments a fork-join model through
            % MODELADAPTER.FJTAG, whose first act is SN_FJ_VALIDATE, so a model
            % that validator refuses is refused whichever method was asked for.
            % The featset cannot state it -- Fork and Join are declared, and the
            % rules are about how they are WIRED (the pairing, the join
            % strategy, the tasks per link, whether an open class is routed
            % through the fork) -- so it is structural, and it is the
            % validator's own body of rules rather than a copy of them.
            %
            % Without it the report offered every ssa.* row on a fork-join model
            % whose Join names no fork, and each one then errored; SolverCTMC
            % gates on the same predicate for the same reason.
            if isa(self.model, 'Composition')
                name = lal_ssa_method(method);
                snapshot = self.model.getModel();
                bool = false;
                if any(arrayfun(@(a) a.discrete, snapshot.agents))
                    reason = ['SolverSSA simulates continuous time; a discrete-time composition (MarkovChain) ' ...
                        'has no holding times to sample.'];
                    return
                end
                if strcmp(name, 'nrm')
                    features = lal_model_features(snapshot);
                    if ~isempty(features)
                        reason = sprintf(['the next-reaction method supports timed hand-declared agents only; ' ...
                            'the composition uses %s actions (use serial).'], strjoin(features, ', '));
                        return
                    end
                end
                bool = any(strcmp(name, {'default', 'serial', 'ssa', 'nrm'}));
                reason = '';
                if ~bool, reason = 'LAL compositions support serial SSA and NRM only.'; end
                return
            end
            if any(strcmpi(method, {'mlmc','ssa.mlmc'}))
                try
                    ssa_mlmc_problem(self.model);
                    bool=true; reason='';
                catch ME
                    bool=false; reason=ME.message;
                end
                return
            end
            [bool, reason] = supportsModelMethod@NetworkSolver(self, method);
            if bool && isa(self.model, 'Network')
                [bool, reason] = sn_fj_supports(self.model.getStruct());
            end
            % The impatience laws and the server counts the State machinery
            % serves, shared with SolverCTMC: solver_ssa.m raises them and the
            % NRM reads the same fields, so every SSA method is bound by them.
            if bool && isa(self.model, 'Network')
                [bool, reason] = solver_ctmc_state_supports(self.model.getStruct(), 'SolverSSA');
            end
            % The NRM engine is the one SSA method with a model class of its
            % own, and the test for it already existed: SOLVER_SSA_ANALYZER
            % consulted it to PREFER the NRM but nothing consulted it to decide
            % whether 'nrm' could be OFFERED, so the report listed ssa.nrm
            % Runnable on every model and an explicit request then raised
            % UnsupportedPolicy from SOLVER_SSA_ANALYZER_NRM. SSA_NRM_ELIGIBLE
            % is now that one predicate with two callers. A marking-dependent
            % firing rate is refused there too (SSA_FIRINGDEP_REFUSAL): only the
            % serial engine applies it, so every other ssa.* row stays offered.
            if bool && isa(self.model, 'Network') && any(strcmpi(method, {'nrm','ssa.nrm'}))
                [bool, reason] = ssa_nrm_refusal(self.model.getStruct());
            end
            % The 'tstep' rules the featset cannot state (one class per
            % FCFS/SIRO station, finite rates and server counts).
            if bool && isa(self.model, 'Network') && any(strcmpi(method, {'tstep','ssa.tstep'}))
                [bool, reason] = ssa_tstep_refusal(self.model.getStruct());
            end
            % A fluid Petri net has one engine, the NRM Petri runner, so 'serial'
            % is withdrawn and every other method is bound by that runner's reach.
            if bool && isa(self.model, 'Network')
                [bool, reason] = ssa_fluid_refusal(self.model.getStruct(), regexprep(lower(method), '^ssa\.', ''));
            end
        end
    end
    
    methods (Static)

        function featSupported = getFeatureSet()
            % FEATSUPPORTED = GETFEATURESET()

            featSupported = SolverFeatureSet;
            featSupported.setTrue({'Sink','Source','Router',...
                'ClassSwitch','Delay','DelayStation','Queue',...
                'Cache','CacheClassSwitcher',...
                'CacheRetrieval', ...
                'MAP','MMPP2','MMAP','MPH', 'APH', 'PH', 'Replayer',...
                'Coxian','Erlang','Exp','HyperExp',...
                'Det','Gamma','Lognormal','Pareto','Uniform','Weibull','LogLogistic','MassAtOrigin',...
                'StatelessClassSwitcher','InfiniteServer',...
                'SharedServer','Buffer','Dispatcher',...
                ... % Finite capacity regions: the NRM sample path honours them.
                'Region', ...
                'Server','JobSink','RandomSource','ServiceTunnel',...
                'SchedStrategy_INF','SchedStrategy_PS',...
                'SchedStrategy_DPS','SchedStrategy_FCFS',...
                'SchedStrategy_GPS','SchedStrategy_LPS','SchedStrategy_SIRO',...
                'SchedStrategy_HOL','SchedStrategy_LCFS',...
                'SchedStrategy_SEPT','SchedStrategy_LEPT',...
                'SchedStrategy_LCFSPR',...
                'SchedStrategy_PSPRIO','SchedStrategy_DPSPRIO','SchedStrategy_GPSPRIO',...
                'SchedStrategy_LCFSPRPRIO','SchedStrategy_FCFSPRPRIO',...
                ... % The rest of the preempt family and LCFS-with-priorities: the
                ... % serial engine drives the same State.afterEventStation arms
                ... % SolverCTMC declares; the NRM has no reaction form for them
                ... % and hands them to the serial engine (ssa_nrm_guards.sched).
                'SchedStrategy_LCFSPI','SchedStrategy_FCFSPR','SchedStrategy_FCFSPI',...
                'SchedStrategy_LCFSPIPRIO','SchedStrategy_FCFSPIPRIO','SchedStrategy_LCFSPRIO',...
                'SchedStrategy_PAS','SchedStrategy_FCFM',...
                'SchedStrategy_OI',...
                'SchedStrategy_RR',...
                'SchedStrategy_POLLING',...
                'PollingTable','PollingOrder','PollingTimer',... % serial method only; NRM refuses them
                'RoutingStrategy_RROBIN',...
                'RoutingStrategy_WRROBIN',...
                'RoutingStrategy_JSQ',...
                'RoutingStrategy_SQ',...
                'RoutingStrategy_SDR',...
                'RoutingStrategy_PROB','RoutingStrategy_RAND',...
                'ReplacementStrategy_RR', 'ReplacementStrategy_FIFO','ReplacementStrategy_SFIFO','ReplacementStrategy_LRU',...
                'ReplacementStrategy_HLRU','ReplacementStrategy_CLIMB','ReplacementStrategy_QLRU',...
                'SchedStrategy_EXT','ClosedClass','SelfLoopingClass','OpenClass',...
                'OpenSignal','ClosedSignal',...
                'SignalType_NEGATIVE','SignalType_CATASTROPHE',...
                ... % Synchronous calls: the serial engine drives the same REPLY
                ... % arms of State.afterEventStation as SolverCTMC; the NRM has
                ... % none and hands the model to it (ssa_nrm_guards.reply).
                'SignalType_REPLY',...
                'SignalBatchRemoval','SignalRemovalPolicy',...
                'Fork','Join','Forker','Joiner',...
                ... % A per-destination tasks-per-link vector is carried as one integer
                ... % weight per branch by the tag construction (fjtag, State.afterFJEvent);
                ... % a random count or a branch probability is not (sn_fj_validate).
                'ForkFanoutVector',...
                'Place', 'Transition', 'Linkage', 'Enabling', 'Inhibiting', 'Timing', 'Firing', 'Storage',...
                ... % Fluid places, flows, guards, impulses and level-dependent rates:
                ... % a PDMP on the NRM Petri runner only (SSA_FLUID_REFUSAL).
                'FluidPlace',...
                'Balking','Reneging','Retrial',...
                'RetrialNonPersistent','OrbitalSearch',...
                'LoadDependence','ClassDependence','JointDependence','GlobalDependence',...
                ... % c-server stations and binding buffers: the serial engine
                ... % walks the same State arms SolverCTMC declares and the NRM
                ... % honours both (test_ssa_nrm_closed_capacity)
                'MultiServer','FiniteCapacity'});
        end
        
        function [bool, featSupported] = supports(model)
            % [BOOL, FEATSUPPORTED] = SUPPORTS(MODEL)
            
            featSupported = SolverSSA.getFeatureSet();
            if isa(model, 'Composition')
                bool = true;   % serial SSA and NRM simulate any finite composition
                return
            end
            featUsed = model.getUsedLangFeatures();
            bool = SolverFeatureSet.supports(featSupported, featUsed);
        end        
               
        function options = defaultOptions()
            % OPTIONS = DEFAULTOPTIONS()

            options = SolverOptions('SSA');
        end

        function libs = getLibrariesUsed(sn, options)
            % GETLIBRARIESUSED Get list of external libraries used by SSA solver
            % SSA uses internal simulation, no external libraries needed
            libs = {};
        end

    end
end
