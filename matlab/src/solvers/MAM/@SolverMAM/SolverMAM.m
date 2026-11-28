classdef SolverMAM < NetworkSolver
    % Matrix-Analytic and RCAT methods solver
    %
    % Implements matrix-analytic methods and RCAT for structured Markov chain analysis.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Access = protected)
        AvgTable = getCompositionAvgTable(self);
    end

    properties (Hidden)
        % A LAL Composition embedding a LINE network is lowered to the level
        % and source agents the LAL methods recognize (lal_mam_lower): the
        % composition the user gave, and the reason a lowering was refused
        % (supportsModelMethod reports it; empty when lowered or not needed).
        lalOriginal_ = []
        lalLoweringReason_ = ''
    end
    
    methods
        function self = SolverMAM(model,varargin)
            % SOLVERMAM Create a Matrix-Analytic Methods solver instance
            %
            % @brief Creates a MAM solver for structured Markov chain analysis
            % @param model Network model to be analyzed via matrix-analytic methods
            % @param varargin Optional parameters (method, tolerance, etc.)
            % @return self SolverMAM instance configured for MAM analysis
            
            self@NetworkSolver(model, mfilename);
            self.setOptions(Solver.parseOptions(varargin, self.defaultOptions));
            if isa(model,'Composition')
                % A LAL composition is solved natively in MATLAB (finite,
                % infinite or network QBD lowerings); no language backend.
                % timespan/cutoff feed only the SolverENV state-vector
                % backend of a Network and no LAL lowering reads them, so
                % they are refused here rather than at the first analysis.
                opts = self.getOptions();
                defaults = self.defaultOptions();
                unknown = {};
                if ~isequal(opts.cutoff, defaults.cutoff), unknown{end+1} = 'cutoff'; end
                if ~isequal(opts.timespan, defaults.timespan), unknown{end+1} = 'timespan'; end
                if ~isempty(unknown)
                    line_error('LINE:unsupported:Option', mfilename, ...
                        'Unsupported LAL MAM option(s): %s', strjoin(unknown, ', '));
                end
                if ~isempty(model.embedded)
                    % embedded LINE networks are lowered to the level and
                    % source agents the LAL methods recognize; a network
                    % outside that structure is refused by supportsModelMethod
                    self.lalOriginal_ = model;
                    try
                        self.model = lal_mam_lower(model);
                    catch err
                        if ~startsWith(err.identifier, 'LINE:unsupported')
                            rethrow(err);
                        end
                        self.lalLoweringReason_ = err.message;
                    end
                end
                return
            end
            self.setLang();
        end
                
        function sn = getStruct(self)
            % QN = GETSTRUCT()
            
            % Get data structure summarizing the model
            if isa(self.model,'Composition')
                sn = self.model.getStruct();
                return
            end
            sn = self.model.getStruct(true);
        end
        
        runtime = runAnalyzer(self, options);
        RD = getCdfRespT(self, R);
        RD = getCdfPassT(self, R);

            function [allMethods] = listValidMethods(self)
            % allMethods = LISTVALIDMETHODS()
            % List valid methods for this solver
            % The names and their order are this solver's row of the method
            % registry (doc/line-methods.json, lineMethodRegistry).
            allMethods = lineMethodRegistry('MAM');
        end

        function featSupported = getMethodFeatureSet(self, method) %#ok<INUSL>
            % Every MAM method shares the solver-level feature envelope, apart
            % from the round-robin split that only 'mna' resolves; the genuine
            % per-method restrictions ('mna', 'ldqbd') are structural and are
            % applied in supportsModelMethod below.
            %
            % Defining this is what lets NetworkSolver.supportsModelMethod name
            % the offending features: with no method feature set it falls back
            % to the coarse supports(model) and returns an empty reason, so the
            % gate could only report "features not supported" without saying
            % which ones.
            featSupported = SolverMAM.getFeatureSet();
            % SETUP/DELAY-OFF IS SOLVER_MAM_BASIC'S ALONE (the hassetup branch
            % of dec.source / dec.poisson): no other MAM algorithm reads
            % sn.hassetup, so every other method drops it here and 'default',
            % which may route to any of them, refuses the combinations that
            % would in supportsModelMethod. FORK-JOIN is served by the
            % synchronizing analyzers only (solver_mam_fj, the mmap
            % decomposition); solver_mam_basic treats a Join as a pass-through,
            % and the mna sweep raises on a Fork, so the plain methods drop it.
            fjNames = {'Fork','Join','Forker','Joiner'};
            switch method
                case 'mna'
                    % deterministic traffic split, open models only; the
                    % closed branch has no counterpart and is rejected in
                    % supportsModelMethod. The flow sweep updates INF, PS and
                    % FCFS stations only: a priority station keeps a zero
                    % queue length (MAM_MNA_APPLICABLE says so by name).
                    featSupported.setTrue({'RoutingStrategy_RROBIN'});
                    featSupported.setFalse([{'SchedStrategy_HOL','SchedStrategy_FCFSPRPRIO', ...
                        'SetupDelayOff'}, fjNames]);
                case 'dec.poisson'
                    featSupported.setFalse(fjNames);
                case 'dec.source.mmap'
                    featSupported.setFalse({'SetupDelayOff'});
                case 'bgchain'
                    featSupported.setFalse([{'SetupDelayOff'}, fjNames]);
                case {'sync.faster', 'sync.slower'}
                    % one M/G/c/K station; the shape is MAM_SYNC_APPLICABLE's
                    featSupported.setFalse([{'SetupDelayOff','SchedStrategy_HOL', ...
                        'SchedStrategy_FCFSPRPRIO','Reneging'}, fjNames]);
                case 'retrial'
                    % The MAP/M/s+G analyzer of solver_mam_retrial, which
                    % 'default' also resolves to; the shape it needs is
                    % structural (MAM_RENEGING_APPLICABLE).
                    featSupported.setTrue({'Reneging'});
                    featSupported.setFalse([{'SetupDelayOff'}, fjNames]);
                case 'dec.mmap'
                    % SOLVER_MAM is an OPEN-network departure-process fixed
                    % point: it iterates on arrival streams a closed population
                    % does not have, and its station ladder serves EXT, FCFS,
                    % HOL, FCFSPRPRIO and PS only. Both restrictions are things
                    % the model HAS, so both belong here rather than in
                    % supportsModelMethod; solver_mam.m raises the matching
                    % message when the method is named by hand. Until this
                    % delta existed the gate offered dec.mmap on a closed model
                    % and the analyzer answered with a table of zeros.
                    % Fork-join goes too: the sweep uses SOLVER_MAM_TRAFFIC, the
                    % plain traffic step, which has no synchronization -- which
                    % is why solver_mam_analyzer routes a fork-join topology
                    % from 'default'/'dec.source' to SOLVER_MAM_FJ and never
                    % here. Left declared, the gate offered dec.mmap on an open
                    % fork-join model and the departure process it then built
                    % had no recurrent state.
                    featSupported.setFalse({'ClosedClass','SelfLoopingClass', ...
                        'SchedStrategy_INF','Fork','Join','Forker','Joiner','SetupDelayOff'});
                case 'default'
                    % LoadDependence and Reneging both reach 'default' through
                    % the shapes it routes to (ldqbd, the reneging analyzer);
                    % outside those shapes supportsModelMethod refuses by name.
                    featSupported.setTrue({'LoadDependence','Reneging'});
                case 'ldqbd'
                    % SOLVER_MAM_LDQBD is the only MAM algorithm that reads
                    % sn.lldscaling: it applies the level-dependent factor in
                    % each departure block. 'default' declares it because the
                    % single-class closed Delay+Queue shape routes there, and
                    % supportsModelMethod refuses a load-dependent model outside
                    % that shape -- a featset cannot see topology, and
                    % solver_mam_basic would otherwise solve every level at the
                    % nominal rate. Every other method keeps refusing.
                    featSupported.setTrue({'LoadDependence'});
                    featSupported.setFalse([{'SetupDelayOff'}, fjNames]);
                case 'censor'
                    % SOLVER_MAM_CENSOR solves SolverCTMC's chain of the network
                    % (SOLVER_CTMC), so it reads sn.lldscaling as that chain
                    % does; the chain has no setup/delay-off clock, and the
                    % prototype stays off fork-join. Whether the chain is a
                    % system of connected LDQBDs is structural and decided by
                    % the analyzer, which refuses by name.
                    featSupported.setTrue({'LoadDependence'});
                    featSupported.setFalse([{'SetupDelayOff'}, fjNames]);
            end
            % STOCHASTIC PETRI NETS are SOLVER_MAM_ISPN's alone, which
            % 'default' routes a net to: a net with one unbounded place is a
            % QBD whose level is that place (Haverkort 1998, ch. 17). No
            % queueing analyzer reads sn.nodeparam, so every other method keeps
            % refusing the names; the iSPN requirements are structural and are
            % checked by SPN_ISPN itself.
            if any(strcmp(method, {'default','ispn'}))
                featSupported.setTrue({'Place','Transition','Linkage','Enabling', ...
                    'Inhibiting','Timing','Firing','Storage'});
            end
            % RETRIAL (recorded since 2026-09-05) is served by solver_mam_retrial
            % alone, which 'default' and 'dec.source' route to on the BMAP/PH/N/N
            % shape (solver_mam_analyzer's shared arm) and 'retrial' names.
            % Every other algorithm reads no sn.retrial* field and would answer
            % with the refused jobs lost, so the base grant is withdrawn there;
            % supportsModelMethod refuses an orbit OUTSIDE that shape for the
            % two routing names, the same way it refuses reneging outside it.
            if ~any(strcmp(method, {'default','dec.source','retrial'}))
                featSupported.setFalse({'Retrial'});
            end
            % FINITECAPACITY (registry name since 2026-09-05): the open-network
            % analyzers carry a finite buffer as a loss buffer (solver_mam_basic
            % M/M/c/K and MMAP[K]/G/1/K, solver_mam and solver_mna_open
            % truncate-and-renormalize, solver_mam_retrial's bufferless N/N
            % station), so the base envelope declares it. The two chains that
            % read no sn.cap withdraw it: the LD-QBD levels run to the
            % population or the cutoff, and the background chain to the state
            % cap. A buffer a CLOSED class can fill is refused for every method
            % by MAM_BUFFER_REFUSAL (a closed job blocks, a loss formula does not).
            if any(strcmp(method, {'ldqbd','bgchain'}))
                featSupported.setFalse({'FiniteCapacity'});
            end
            % LCFS-PR is solved by solver_mam_basic alone (Takine's matrix
            % product form), which 'default', 'dec.source' and 'dec.poisson'
            % reach; every other algorithm would serve the station FCFS or
            % refuse it, so the base grant is withdrawn there.
            if ~any(strcmp(method, {'default','dec.source','dec.poisson'}))
                featSupported.setFalse({'SchedStrategy_LCFSPR'});
            end
        end

        function reason = unsupportedMethodReason(self, method) %#ok<INUSL>
            % REASON = UNSUPPORTEDMETHODREASON(METHOD)
            %
            % The forwarding address for the RCAT names, which are SolverAG's
            % now. Asks nothing of the model, so runAnalyzerChecks can call it
            % before the struct is built; supportsModelMethod returns the same
            % string, so a caller gets one answer whichever gate it meets first.
            reason = '';
            if any(strcmp(method, {'inap','inaprc','inapinf','exact'}))
                reason = sprintf(['The %s method moved to SolverAG: RCAT decomposes the ' ...
                    'model into cooperating agents rather than decomposing traffic, and no ' ...
                    'MAM algorithm shares its machinery. Use SolverAG(model,''%s'').'], ...
                    method, method);
            end
        end

        function errId = unsupportedRefusalId(self, method, reason)
            % ERRID = UNSUPPORTEDREFUSALID(METHOD, REASON)
            % The censor size screen (mam_censor_applicable) refuses with
            % LINE:unsupported:StateSpace, the id the analyzer raises for the
            % same cap on the generated chain; any other refusal is the base rule.
            if nargin < 3
                reason = '';
            end
            if strcmp(method, 'censor') && contains(reason, 'censor_states_max')
                errId = 'LINE:unsupported:StateSpace';
                return
            end
            errId = unsupportedRefusalId@NetworkSolver(self, method, reason);
        end

        function [bool, reason] = supportsModelMethod(self, method)
            % Method-aware gate for the genuine per-method restrictions of the
            % MAM analyzer (mirrors the inline guards in solver_mam_analyzer):
            % 'mna' does not support mixed open/closed models, and 'ldqbd'
            % requires a single-class model. All other methods rely on the
            % coarse MAM feature set and the analyzer's topology-based routing
            % (e.g. a Fork-Join model on 'default'/'dec.source' is routed to the
            % FJ solver, not rejected).
            % A LAL Composition has its own method set (finiteqbd,
            % reachableqbd, infiniteqbd and the network lowerings).
            if isa(self.model, 'Composition')
                if ~isempty(self.lalLoweringReason_)
                    bool = false;
                    reason = self.lalLoweringReason_;
                    return
                end
                [bool, reason] = lal_mam_supports(self.model.getModel(), method, self.getOptions());
                return
            end
            if any(strcmpi(char(method), {'finiteqbd', 'reachableqbd', 'infiniteqbd', 'jackson', 'parallelqbd', 'marked.thinning'}))
                bool = false;
                reason = 'This MAM method requires a LAL Composition.';
                return
            end
            sn = self.model.getStruct();
            % The RCAT methods moved to SolverAG. Name them here rather than
            % letting listValidMethods report an unknown method, so a caller
            % carrying an old options.method is told where they went. The text
            % comes from unsupportedMethodReason, which runAnalyzerChecks also
            % asks, so the gate above the dispatcher and this one cannot drift
            % into two answers.
            moved = self.unsupportedMethodReason(method);
            if ~isempty(moved)
                bool = false;
                reason = moved;
                return;
            end
            % G-network signals belong to the RCAT analyzer alone: no MAM
            % algorithm reads sn.issignal, so every one of them would solve the
            % model with the signals turned into ordinary customers and report
            % that as the answer. Refuse by name so the message says where to go.
            if isfield(sn, 'issignal') && ~isempty(sn.issignal) && any(sn.issignal)
                bool = false;
                reason = sprintf(['The %s method does not support G-network signals: no MAM ' ...
                    'algorithm reads sn.issignal, so this method would solve the model with ' ...
                    'every signal turned into an ordinary customer. Use SolverAG, whose ' ...
                    'RCAT methods are the only ones that model signals.'], method);
                return;
            end
            % A slotted model is routed to SOLVER_MAM_DT before the method name
            % is read, so its scope binds every method; the predicate is the
            % one solver_mam_dt raises with.
            isDiscreteTime = sn_is_discrete_time(sn, self.getOptions());
            if isDiscreteTime
                [dtOk, dtWhy] = mam_dt_supports(sn);
                if ~dtOk
                    bool = false;
                    reason = dtWhy;
                    return;
                end
            end
            % A finite buffer a closed class can fill: no MAM analyzer blocks,
            % so every method refuses it (the open loss case is the one the
            % envelope declares). Same predicate solver_mam_analyzer raises.
            bufferWhy = mam_buffer_refusal(sn);
            if ~isempty(bufferWhy)
                bool = false;
                reason = bufferWhy;
                return;
            end
            % A retrial orbit reaches 'default' and 'dec.source' only through
            % the BMAP/PH/N/N shape their shared arm routes to solver_mam_retrial
            % on (QSYS_IS_RETRIAL); outside it the arm falls through to
            % solver_mam_basic, which reads no sn.retrial* field and would
            % answer with the refused jobs lost. Refuse by name instead, as the
            % reneging-outside-the-shape rule below does for 'default'.
            if any(strcmp(method, {'default','dec.source'})) && mam_has_retrial(sn)
                [isRetrialShape, retInfo] = qsys_is_retrial(sn);
                if ~isRetrialShape
                    bool = false;
                    reason = sprintf(['This model declares a retrial orbit outside the BMAP/PH/N/N ' ...
                        'bufferless shape (one open class, one bufferless Queue with a RETRIAL drop ' ...
                        'rule, exponential retrial and orbit abandonment, unlimited attempts) that ' ...
                        'the %s method solves through the retrial analyzer; dec.source ' ...
                        'would ignore the orbit. %s Use SolverLDES for any retrial law, or ' ...
                        'SolverCTMC/SolverSSA for an exponential retrial delay with unlimited ' ...
                        'attempts and no orbit abandonment.'], method, retInfo.errorMsg);
                    return;
                end
            end
            % A BMAP SERVICE is a BULK SERVER (one firing completes several
            % jobs). No MAM analyzer reads the batch blocks: every route took the
            % BMAP as the MAP of its firing epochs, one job per firing, and
            % answered a saturated queue (QLen Inf at a stable station).
            for ist = 1:sn.nstations
                if sn.sched(ist) == SchedStrategy.EXT
                    continue
                end
                for r = 1:sn.nclasses
                    if sn.procid(ist,r) == ProcessType.BMAP || sn.procid(ist,r) == ProcessType.BMMAPT
                        bool = false;
                        reason = sprintf(['Station %s serves class %s with a batch (BMAP) process, i.e. ' ...
                            'a bulk server whose firing completes several jobs. SolverMAM has no ' ...
                            'bulk-server analysis and would read it as a one-job-per-firing MAP. ' ...
                            'Use SolverLDES.'], sn.nodenames{sn.stationToNode(ist)}, sn.classnames{r});
                        return;
                    end
                end
            end
            % A BMAP SOURCE with batches larger than one is read by the batch
            % blocks only on the BMAP/PH/N/N retrial route. Every other route
            % took it as the MAP of its batch epochs, one job per batch, and
            % answered the batch rate as the throughput (0.6 for a 1.02 jobs/s
            % stream). sn.proc holds {D0, D1_total, D_1, ..., D_B}, so B > 1
            % iff it has more than three blocks.
            onRetrialRoute = any(strcmp(method, {'default','dec.source','retrial'})) ...
                && mam_has_retrial(sn) && qsys_is_retrial(sn);
            if ~onRetrialRoute
                for ist = find(sn.sched(:)' == SchedStrategy.EXT)
                    for r = 1:sn.nclasses
                        if (sn.procid(ist,r) == ProcessType.BMAP || sn.procid(ist,r) == ProcessType.BMMAPT) ...
                                && iscell(sn.proc{ist}{r}) && numel(sn.proc{ist}{r}) > 3
                            bool = false;
                            reason = sprintf(['Source %s emits class %s as batches (BMAP). SolverMAM reads ' ...
                                'the batch blocks only on the BMAP/PH/N/N retrial route; elsewhere it ' ...
                                'would count one job per batch. Use SolverMVA (M^X/G/1, ''mxg1''), ' ...
                                'SolverLDES, or SolverJMT.'], sn.nodenames{sn.stationToNode(ist)}, sn.classnames{r});
                            return;
                        end
                    end
                end
            end
            hasSetup = isfield(sn, 'hassetup') && any(sn.hassetup);
            % A net reaches the ispn analyzer only, and holds Places,
            % Transitions, Sources and Sinks only (SOLVER_MAM_ISPN refuses
            % anything else by name); the 'ispn' method needs a net.
            hasPlace = any(sn.nodetype == NodeType.Place);
            if strcmp(method, 'ispn') && ~hasPlace
                bool = false;
                reason = ['The ispn method solves stochastic Petri nets with one unbounded ' ...
                    'place; this model holds no Place.'];
                return;
            end
            if hasPlace && any(strcmp(method, {'default','ispn'}))
                other = sn.nodetype ~= NodeType.Place & sn.nodetype ~= NodeType.Transition ...
                    & sn.nodetype ~= NodeType.Source & sn.nodetype ~= NodeType.Sink;
                if any(other)
                    bool = false;
                    reason = ['SolverMAM solves a stochastic Petri net with the ispn method, ' ...
                        'which needs a pure net of Places, Transitions, a Source and a Sink; ' ...
                        'this model mixes in queueing nodes. Use SolverCTMC or SolverJMT.'];
                    return;
                end
                [bool, reason] = supportsModelMethod@NetworkSolver(self, method);
                return;
            end
            switch method
                case 'default'
                    % getMethodFeatureSet declares LoadDependence for 'default'
                    % because the single-class closed Delay+Queue shape routes
                    % to solver_mam_ldqbd, which reads sn.lldscaling. Outside
                    % that shape 'default' falls through to solver_mam_basic,
                    % which never reads the field and would solve every level at
                    % the nominal rate, so refuse by name here. The shape is
                    % MAM_LDQBD_APPLICABLE's closed regime, the predicate the
                    % analyzer routes on.
                    if sn_has_load_dependence(sn) && any(sn.lldscaling(:) ~= 1)
                        [ldOk, ~, ldRegime] = mam_ldqbd_applicable(sn);
                        if ~ldOk || ~strcmp(ldRegime, 'closed') || hasSetup
                            bool = false;
                            reason = ['This model uses load-dependent service rates outside the ' ...
                                'single-class closed Delay+Queue shape that the default method routes ' ...
                                'to the level-dependent QBD (solver_mam_ldqbd); the dec.source ' ...
                                'decomposition it would otherwise use does not read the scaling and ' ...
                                'would solve every level at the nominal rate. Call method ''ldqbd'' ' ...
                                'directly, which refuses by name if the shape still does not fit.'];
                            return;
                        end
                    end
                    % Reneging reaches 'default' through the MAP/M/s+G analyzer
                    % of solver_mam_retrial and nowhere else: dec.source would
                    % serve the patience as if it were absent. Same predicate
                    % the analyzer decides on.
                    if mam_declares_reneging(sn)
                        [renOk, renInfo] = mam_reneging_applicable(sn);
                        if ~renOk
                            bool = false;
                            reason = sprintf(['This model declares a reneging patience outside the ' ...
                                'MAP/M/s+G shape (one Source, one FCFS Queue with exponential service, ' ...
                                'one open class) that the default method solves through the reneging ' ...
                                'analyzer; dec.source would ignore the patience. %s Use SolverCTMC, ' ...
                                'SolverSSA, SolverJMT or SolverLDES.'], renInfo.errorMsg);
                            return;
                        end
                    end
                    % Setup/delay-off is served by solver_mam_basic only, and a
                    % fork-join, retrial or reneging topology routes 'default'
                    % elsewhere, where the setup would be dropped on the floor.
                    if hasSetup && (sn_has_fork_join(sn) || qsys_is_retrial(sn) ...
                            || mam_has_reneging_patience(sn))
                        bool = false;
                        reason = ['This model combines setup/delay-off times with a fork-join, ' ...
                            'retrial or reneging topology; only the dec.source decomposition ' ...
                            'honours setup times, and the default method routes such a topology ' ...
                            'to an analyzer that does not read them. Use SolverJMT or SolverLDES.'];
                        return;
                    end
                case 'mna'
                    % The correctness rules of the two mna sweeps, which the
                    % analyzer's 'mna' arm raises with; see MAM_MNA_APPLICABLE.
                    [mnaOk, mnaWhy] = mam_mna_applicable(sn);
                    if ~mnaOk
                        bool = false;
                        reason = mnaWhy;
                        return;
                    end
                case 'ldqbd'
                    % A TRANSIENT ldqbd RUN IS A DIFFERENT PREDICATE, and asking
                    % the steady-state one about it refuses models the analyzer
                    % would have solved. runAnalyzer routes isTran && 'ldqbd' to
                    % solver_mam_transient_qbd whenever
                    % mam_transient_qbd_applicable accepts -- the Laplace-domain
                    % route written FOR correlated MAP arrival/service -- and
                    % only otherwise to solver_mam_ldqbd_transient. Gating both
                    % on mam_ldqbd_applicable, which takes Poisson arrivals
                    % only, made that branch unreachable for exactly the models
                    % it exists to serve: mam_transient_mapmap1 was refused here
                    % with "Open LDQBD method currently supports Poisson
                    % (exponential) arrivals only" while the JAR, python and C++
                    % all solved it (they ask their own applicable() first,
                    % SolverMAM.java:427 and solver_mam_get_tran_avg). The
                    % condition below is runAnalyzer's, so the gate and the
                    % dispatcher cannot answer differently.
                    tspan = self.options.timespan;
                    isTran = numel(tspan) >= 2 && ~isinf(tspan(2));
                    if ~(isTran && mam_transient_qbd_applicable(sn))
                        [ldOk, ldWhy] = mam_ldqbd_applicable(sn);
                        if ~ldOk
                            bool = false;
                            reason = ldWhy;
                            return;
                        end
                    end
                case 'retrial'
                    % A "must be present" rule, which a feature set cannot
                    % state: it says which constructs are ACCEPTED, so it can
                    % refuse a model for having something and never for lacking
                    % it. solver_mam_retrial needs an impatience configuration
                    % to analyze; MAM_RETRIAL_APPLICABLE is the same predicate
                    % solver_mam_analyzer asks before running it.
                    [retrialOk, retrialWhy] = mam_retrial_applicable(sn);
                    if ~retrialOk
                        bool = false;
                        reason = retrialWhy;
                        return;
                    end
                case {'sync.faster', 'sync.slower'}
                    % One M/G/c/K station of a deterministic or phase-type law:
                    % MAM_SYNC_APPLICABLE, which the analyzer arm also asks.
                    [syncOk, syncWhy] = mam_sync_applicable(sn, self.getOptions());
                    if ~syncOk
                        bool = false;
                        reason = syncWhy;
                        return;
                    end
                case 'bgchain'
                    % The closed classes ARE the background chain (a purely
                    % closed model is its degenerate, exact case), no class
                    % priorities, no fork-join, and a chain within the state
                    % cap: MAM_BGCHAIN_APPLICABLE, which the analyzer's default
                    % chooser and solver_mam_bgchain itself also ask.
                    [bgOk, bgWhy] = mam_bgchain_applicable(sn, self.getOptions());
                    if ~bgOk
                        bool = false;
                        reason = bgWhy;
                        return;
                    end
                case 'censor'
                    % dense level blocks: refuse a chain whose worst-case
                    % size is above options.config.censor_states_max, the
                    % cap solver_mam_censor applies to the generated chain
                    [cOk, cWhy] = mam_censor_applicable(sn, self.getOptions());
                    if ~cOk
                        bool = false;
                        reason = cWhy;
                        return;
                    end
            end
            [bool, reason] = supportsModelMethod@NetworkSolver(self, method);
        end
end
    
    methods (Static)

        function featSupported = getFeatureSet()
            % FEATSUPPORTED = GETFEATURESET()

            featSupported = SolverFeatureSet;
            % MAM features
            featSupported.setTrue({'Sink','Source',...
                'Fork','Join','Forker','Joiner',... % Fork-Join support (via FJ_codes)
                'Delay','DelayStation','Queue',...
                'APH','Coxian','Erlang','Exp','HyperExp','MMPP2','MAP','MMAP','MPH','DMAP','ME','RAP',...
                'Det','Gamma','Lognormal','Pareto','Uniform','Weibull','LogLogistic','MassAtOrigin',...
                'StatelessClassSwitcher','InfiniteServer',...
                'ClassSwitch', ...
                'SharedServer','Buffer','Dispatcher',...
                'Server','JobSink','RandomSource','ServiceTunnel',...
                'SchedStrategy_INF','SchedStrategy_PS','SchedStrategy_HOL',...
                'SchedStrategy_FCFSPRPRIO',... % solver_mam_basic: MMAPPH1PRPR
                'SchedStrategy_FCFS',...
                'SchedStrategy_LCFSPR',... % solver_mam_basic: Takine's MMAP[K]/G[K]/1 LCFS-PR
                'RoutingStrategy_PROB','RoutingStrategy_RAND',...
                'ClosedClass','SelfLoopingClass',...
                'OpenClass'});
            % Add BMAP/PH/N/N retrial queue features. 'Retrial' is kept by the
            % names that route to solver_mam_retrial only (getMethodFeatureSet).
            featSupported.setTrue({'Retrial', 'BMAP', 'PH'});
            % c-server stations (every analyzer reads sn.nservers; the slotted
            % path's single-server rule stays structural in mam_dt_supports)
            % and finite buffers as LOSS buffers, see getMethodFeatureSet and
            % mam_buffer_refusal for the closed-class refusal.
            featSupported.setTrue({'MultiServer', 'FiniteCapacity'});
            % Discrete-time (slotted) lattice laws, solved by the Q-MAM
            % discrete-time queues; see solver_mam_dt
            featSupported.setTrue({'Geometric', 'DiscreteUniform'});
            % Setup/delay-off: open stations are solved exactly by
            % qbd_setupdelayoff, closed stations by qbd_setupdelayoff_closed on
            % the finite level-dependent chain (BUG-78, 2026-09; it replaced a
            % per-instance cold-start race that carried no queueing term). The
            % closed analysis is exact at a single server with exponential
            % service and no load dependence, which is the regime
            % isClosedDelayQueue routes to ldqbd; outside it the dec.source
            % decomposition carries the same chain approximately.
            featSupported.setTrue({'SetupDelayOff'});
        end
        
        function [bool, featSupported] = supports(model)
            % [BOOL, FEATSUPPORTED] = SUPPORTS(MODEL)
            if isa(model, 'Composition')
                % LAL compositions are gated per method by supportsModelMethod.
                bool = true; featSupported = [];
                return
            end
            featUsed = model.getUsedLangFeatures();
            featSupported = SolverMAM.getFeatureSet();
            bool = SolverFeatureSet.supports(featSupported, featUsed);
        end
        
        function options = defaultOptions()
            % OPTIONS = DEFAULTOPTIONS()
            options = SolverOptions('MAM');
            % LAL Composition options (lal_mam_run): the phase and state
            % limits of the exact QBD, the level agent (empty = the unique
            % agent with states n_0..n_K), the offered-traffic method
            % ('auto', 'exact', 'compress' or 'interpos'), the compression
            % of a fitted marked process, and the time horizon and relative
            % tolerance of the traffic count-covariance fit.
            options.lal_max_phases = 64;
            options.lal_max_states = 50000;
            options.lal_level_agent = [];
            options.lal_traffic_method = 'auto';
            options.lal_compress_method = 'exponential';
            options.lal_fit_time = 1.0;
            options.lal_fit_tolerance = 0.05;
        end

        function methods = listLALMethods()
            % METHODS = LISTLALMETHODS()
            % Methods available for a LAL Composition: 'default' selects
            % among the seven lowerings below.
            methods = {'default', 'finiteqbd', 'reachableqbd', 'infiniteqbd', ...
                'jackson', 'dec.source', 'parallelqbd', 'marked.thinning'};
        end

        function libs = getLibrariesUsed(sn, options)
            % GETLIBRARIESUSED Get list of external libraries used by MAM solver
            % Detect libraries used by MAM solver based on topology and method
            libs = {};

            % MAMSolver used for matrix-analytic methods (M/G/1, GI/M/1 types)
            % This includes default and decomposition methods
            if ismember(options.method, {'default', 'dec.source', 'dec.mmap', 'dec.poisson', 'dec.source.mmap'})
                libs{end+1} = 'MAMSolver';
            end

            % Q-MAM used by the traffic-split method; the RCAT methods that
            % also used it moved to SolverAG.
            if ismember(options.method, {'mna'})
                libs{end+1} = 'Q-MAM';
            end

            % SMCSolver used for QBD (Quasi-Birth-Death) analysis
            % Currently available but not actively used in default paths
            % Uncomment when QBD methods are activated:
            % if ismember(options.method, {'qbd'})
            %     libs{end+1} = 'SMCSolver';
            % end

            % BUTools usage detection (via KPCToolbox MAP functions)
            % BUTools is used when analyzing MAP/PH distributions
            if ~isempty(sn) && isfield(sn, 'proc') && ~isempty(sn.proc) && any(~cellfun(@isempty, sn.proc(:)))
                libs{end+1} = 'BUTools';
            end

            % Remove duplicates and maintain order
            libs = unique(libs, 'stable');
        end
    end
end
