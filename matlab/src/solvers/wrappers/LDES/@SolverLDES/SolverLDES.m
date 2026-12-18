classdef SolverLDES < NetworkSolver
    % SolverLDES LDES solver using SSJ library
    %
    % SolverLDES implements a discrete-event simulation solver that uses the SSJ
    % (Stochastic Simulation in Java) library to analyze queueing networks.
    % It supports open and closed networks with various service distributions,
    % scheduling strategies, and advanced node types.
    %
    % For LayeredNetwork (LQN) models, SolverLDES also supports LDES simulation.
    %
    % @brief Discrete-event simulation solver using SSJ library
    %
    % Example:
    % @code
    % solver = SolverLDES(model, 'samples', 1000000, 'seed', 23000);
    % solver.getAvg();  % Run LDES simulation
    % @endcode
    %
    % Passing an auxiliary solver as first optional argument warm-starts the
    % simulation from that solver's steady-state solution (see initFromSolver):
    % @code
    % solver = SolverLDES(model, SolverMVA(model), 'samples', 50000);
    % @endcode
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        function self = SolverLDES(model, varargin)
            % SOLVERLDES Create an LDES solver instance
            %
            % @brief Creates a Discrete Event Simulation solver
            % @param model Network model or path to a JMT file (.jsimg/.jsim/.jsimw/.jmva)
            % @param varargin Optional parameters (samples, seed, method, etc.)
            % @return self SolverLDES instance configured for simulation

            % Accept a JMT file path in place of a Network object
            if ischar(model) || isstring(model)
                model = JMT2LINE(char(model));
            end
            % An auxiliary solver passed as first optional argument requests a
            % warm start: its steady-state distribution decides the initial
            % simulation state (see initFromSolver).
            initSolver = [];
            if ~isempty(varargin) && isa(varargin{1}, 'NetworkSolver')
                initSolver = varargin{1};
                varargin(1) = [];
            end
            % A LayeredNetwork the layered engine cannot simulate is refused
            % here, in the gate's own words (ldes_ln_refusal).
            if isa(model, 'LayeredNetwork')
                [why, whyId] = ldes_ln_refusal(model);
                if ~isempty(why)
                    line_error(whyId, mfilename, why);
                end
            end
            self@NetworkSolver(model, mfilename);
            self.setOptions(Solver.parseOptions(varargin, self.defaultOptions));
            self.options.lang = 'java';
            % Every model is fully JSON-mediated: it is NOT marshalled to a
            % Java object (no self.obj, no model.obj), so runAnalyzer uses the
            % subprocess JSON path and repeated solvers keep independent
            % MATLAB-side transient handles (NetworkSolver.initHandles). A
            % LayeredNetwork took the in-process Java ensemble (JLINE.SolverLDES)
            % until 2026-11-14; it now writes the LayeredNetwork document and
            % reads the layered ldes-result back (runAnalyzer, getAvgLayered).
            if ~isempty(initSolver)
                self.initFromSolver(initSolver);
            end
        end

        function sn = getStruct(self)
            % QN = GETSTRUCT()

            % Get data structure summarizing the model
            if isa(self.model, 'LayeredNetwork')
                sn = self.model.getStruct();
            else
                % The LDES refusal of an uncapped OI/PAS station must precede
                % the initial-state pass, which refuses it without naming it.
                ldes_require_finite_pas_buffers(self.model);
                sn = self.model.getStruct(true);
            end
        end

        function bool = supportsTransientAnalysis(self) %#ok<MANU>
            % Transient averages are available (simulation restricted to options.timespan).
            bool = true;
        end

        function [allMethods] = listValidMethods(self)
            % allMethods = LISTVALIDMETHODS()
            % List valid methods for this solver.
            %
            % 'parallel' asks the engine for INDEPENDENT REPLICATIONS and the
            % mean over them, which is what the parallel analyzer is; it is not
            % a second engine. solveCli turns the name into --replications,
            % taking options.replications when set and 8 otherwise. 'para' is
            % its short spelling, as in SolverSSA.
            % The names and their order are this solver's row of the method
            % registry (doc/line-methods.json, lineMethodRegistry).
            allMethods = lineMethodRegistry('LDES');
        end

        function bool = isStochasticMethod(self, method) %#ok<INUSD>
            % BOOL = ISSTOCHASTICMETHOD(METHOD)
            % LDES is a discrete-event simulator; all methods are stochastic.
            bool = true;
        end

        function [bool, reason] = supportsModelMethod(self, method)
            % [BOOL, REASON] = SUPPORTSMODELMETHOD(METHOD)
            % A LayeredNetwork carries no flat feature set, so the base gate
            % would fall back to supports(model) and lose the reason: ask the
            % LQN predicate directly. A Network takes the base gate, which
            % compares getFeatureSet() with what the model uses; 'default',
            % 'para' and 'parallel' drive one engine and share it.
            if isa(self.model, 'LayeredNetwork')
                [bool, reason] = ldes_ln_refusal(self.model);
                return
            end
            [bool, reason] = supportsModelMethod@NetworkSolver(self, method);
        end
    end

    methods (Static)

        function featSupported = getFeatureSet()
            % FEATSUPPORTED = GETFEATURESET()

            featSupported = SolverFeatureSet;
            featSupported.setTrue({'Sink', 'Source', ...
                'Queue', 'Delay', ...
                'Fork', 'Join', 'Forker', 'Joiner', ... % Fork-Join node support
                'JoinPartial', ... % quorum join: fires at the k-th sibling, stragglers discarded on arrival
                ... % Variable forking levels: linemodel_save writes fanOutByDest, fanOutDist
                ... % and fanOutProb, the jar engine reads fanOutLink/fanOutProb/fanOutDist
                ... % (Solver_ssj.isVariableFork) and the C++ engine fan_out_link/_prob/_dist,
                ... % both drawing the degree at the fork epoch.
                'ForkFanoutVector', 'ForkFanoutRandom', 'ForkBranchProbability', ...
                'Place', 'Transition', ... % Petri net node support
                'QueueingPlace', ... % Queueing place (QPN embedded queue): FCFS/LCFS/SIRO/INF, renewal service
                'Linkage', 'Enabling', 'Inhibiting', 'Timing', 'Firing', 'Storage', ... % Petri net section support
                'Logger', 'LogTunnel', ... % Logger node support
                'Buffer', ...  % Finite buffer capacity support
                'Region', ...  % Finite capacity region support
                'Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2', 'MAP', 'DMAP', 'MMAP', 'BMAP', 'MMPP2', 'ME', 'RAP', 'Immediate', 'Disabled', 'Replayer', 'Trace', ... % Trace is an alias of Replayer
                ... % MPH: the RENEWAL marked family, D0 = S and D1k = s_k*alpha. It lowers to
                ... % the same M3A cell as an MMAP, so the marked sampler and the mark->class
                ... % routing at a Source serve it unchanged.
                'MPH', ...
                'Det', 'Uniform', 'Gamma', 'Pareto', 'Weibull', 'LogLogistic', 'MassAtOrigin', 'Lognormal', ... % Additional continuous distributions
                'Geometric', ... % Lattice-valued interarrival/service time on {1,2,...} (Geo/Geo/1 and slotted models)
                'Bernoulli', 'Binomial', 'Poisson', ... % Counting distributions; zero atom becomes an immediate interval (continuous mode only)
                'DiscreteUniform', ... % Lattice-valued on {min..max}, drawn through SSJ's
                ... % UniformIntDist inverse with the bounds recovered from the (mean, SCV) pair
                'NHPP', ... % Piecewise-constant-intensity non-homogeneous Poisson process
                'NNPP', ... % Nonstationary non-Poisson ARRIVAL process: Lewis-Shedler thinning (C = 1)
                ... % or SCIATA (C ~= 1) of a Weibull renewal process in majorizing mean-value
                ... % space; the engines refuse it as a service process and in slotted mode.
                ... % Time-inhomogeneous MAP: the piecewise-constant (D0,D1) schedule is
                ... % simulated exactly by carrying the phase across a breakpoint. MAPt serves
                ... % as an ARRIVAL and as a SERVICE process; as service its phase also carries
                ... % across successive services, so the stream is correlated as well as
                ... % non-stationary. A MAPt or PHt SERVICE is walked from the SERVICE START
                ... % epoch, so processor sharing, preemption, load dependence and
                ... % heterogeneous servers are rejected at runtime by both engines.
                'MAPt', 'PHt', ...
                ... % MMAPt: MAPt and MMAP crossed. Same schedule walk as MAPt with its
                ... % arrival arm split across the mark blocks, at no extra draw, so a K = 1
                ... % MMAPt reproduces the MAPt with the same matrices sample path for sample
                ... % path. At a Source the mark selects the class of the arriving job; as
                ... % SERVICE the mark is discarded and the same restriction as MAPt applies.
                ... % MPHt is stored lowered to MMAPt form segment by segment, so one walk
                ... % serves both exactly as one MAPt walk serves MAPt and PHt.
                'MMAPt', 'MPHt', ...
                ... % BMMAPt: the same schedule walk again, with the arrival arm split
                ... % across (mark, batch) blocks accumulated destination-major then
                ... % mark-minor then batch-minor, so neither label costs a draw and a
                ... % B = 1 BMMAPt reproduces the MMAPt sample path for sample path. At a
                ... % Source one epoch releases a batch of jobs that all carry the mark's
                ... % class; as SERVICE it is a bulk server (BMSP) completing a batch per
                ... % firing with the mark discarded, so it inherits BOTH the BMAP
                ... % single-server/single-class/FCFS restriction and the MAPt
                ... % service-start-epoch one.
                'BMMAPt', ...
                'Server', 'JobSink', 'RandomSource', ...
                'InfiniteServer', 'SharedServer', 'ServiceTunnel', 'DelayStation', ... % internal station-section markers
                'SchedStrategy_FCFS', 'SchedStrategy_INF', ...
                'SchedStrategy_HOL', ... % Priority scheduling (FCFS with priorities)
                'SchedStrategy_FCFSPRIO', ... % FCFS with priorities (non-preemptive)
                'SchedStrategy_PS', ... % Processor Sharing
                'SchedStrategy_DPS', ... % Discriminatory Processor Sharing
                'SchedStrategy_GPS', ... % Generalized Processor Sharing
                'SchedStrategy_LCFS', ... % Last Come First Served (non-preemptive)
                'SchedStrategy_LCFSPR', ... % LCFS Preemptive Resume
                'SchedStrategy_LCFSPI', ... % LCFS Preemptive Independent
                'SchedStrategy_FCFSPR', ... % FCFS Preemptive Resume
                'SchedStrategy_FCFSPI', ... % FCFS Preemptive Independent
                'SchedStrategy_LPS', ... % Longest Processing time first Shortest
                'SchedStrategy_SIRO', ...
                'SchedStrategy_SJF', 'SchedStrategy_LJF', ...
                'SchedStrategy_LEPT', ...
                'SchedStrategy_SEPT', ...
                'SchedStrategy_SRPT', ... % Shortest Remaining Processing Time (preemptive)
                'SchedStrategy_SRPTPRIO', ... % SRPT with priorities
                'SchedStrategy_PSJF', ... % Preemptive Shortest Job First
                'SchedStrategy_FB', ... % Feedback / Least Attained Service
                'SchedStrategy_LRPT', ... % Longest Remaining Processing Time
                'SchedStrategy_EXT', ...
                'SchedStrategy_POLLING', ... % Polling scheduling (GATED, EXHAUSTIVE, KLIMITED, DECREMENTING, GLIMITED)
                'PollingTable', 'PollingOrder', 'PollingTimer', ... % polling table, load-dependent order, visit timers
                'SchedStrategy_PSPRIO', 'SchedStrategy_DPSPRIO', 'SchedStrategy_GPSPRIO', ... % PS/DPS/GPS with priorities
                'SchedStrategy_LCFSPRIO', 'SchedStrategy_LCFSPRPRIO', 'SchedStrategy_LCFSPIPRIO', ... % LCFS priority variants
                'SchedStrategy_FCFSPRPRIO', 'SchedStrategy_FCFSPIPRIO', ... % FCFS preemptive priority variants
                'SchedStrategy_FSP', ... % Fair Sojourn Protocol (virtual PS finish time ranking)
                'SchedStrategy_PAS', ... % Pass-and-swap (order-independent) queue
                'SchedStrategy_OI', ... % Order-independent queue (PAS with empty swap graph)
                'SchedStrategy_RR', ... % Round robin with a finite quantum (Haverkort 6.4), Det quantum included
                'SchedStrategy_EDD', 'SchedStrategy_EDF', 'SchedStrategy_SETF', ... % Deadline/elapsed-time disciplines
                'Router', 'Dispatcher', ... % Router node support (Dispatcher is the internal router section)
                'ClassSwitch', 'StatelessClassSwitcher', ... % Class switching node support
                'Cache', 'CacheClassSwitcher', ... % Cache node support with replacement policies (LRU, FIFO, Strict FIFO, RR)
                'CacheRetrieval', ...
                'CacheItemSize', ... % per-item storage costs with per-list cost caps
                'RoutingStrategy_PROB', 'RoutingStrategy_RAND', ...
                'RoutingStrategy_RROBIN', 'RoutingStrategy_WRROBIN', ...
                'RoutingStrategy_JSQ', ... % Join the Shortest Queue
                'RoutingStrategy_SQ', ... % Power of K Choices routing
                'RoutingStrategy_SDR', ... % Krzesinski (1987) product-form state-dependent routing
                'OpenClass', ...
                'ClosedClass', ...
                'SelfLoopingClass', ...
                'OpenSignal', ...           % G-network signal class in open networks
                'ClosedSignal', ...         % G-network signal class in closed networks
                'SignalType_NEGATIVE', ...
                'SignalType_REPLY', ...
                'SignalType_CATASTROPHE', ...
                'SignalBatchRemoval', ...   % Engine reads sn.signalremdist
                'SignalRemovalPolicy', ...  % Engine reads sn.signalrempolicy
                'LoadDependence', ... % Load-dependent service rates
                'ClassDependence', ... % Class-dependent service rate handles (setLimitedClassDependence)
                'JointDependence', ... % Joint-dependent (non-product-form) service rate handles (setJointDependence)
                ... % setGlobalDependence: phi(n) is read at the FULL population, so it couples
                ... % the stations. The engine caches phi and re-times every completion in
                ... % flight at the event boundary after the population moves, which is exact
                ... % for memoryless service and the same approximation as load/class
                ... % dependence otherwise.
                'GlobalDependence', ...
                ... % setServerParallelism: a class-r job seizes n servers at once and holds
                ... % them for the whole of its service, so the station runs at most
                ... % floor(c/n) of them and reports n occupied servers per job.
                'ServerParallelism', ...
                'SetupDelayOff', ...  % Engine simulates the SETUP/DELAYOFF server states
                'Balking', ...        % Engine reads sn.balkingStrategy / balkingThresholds
                'Reneging', ...       % Engine collects renegingRate / avgRenegingWaitTime
                'Retrial', ...        % Engine collects retrialDropped and successful retries
                'BatchArrival', ...   % Source.setArrivalBatch: linemodel_save writes arrivalBatch, the engine reads sn.arrivalbatch
                ... % setBreakdown: the server alternates up/down on the breakdownMu/repairMu
                ... % clocks, a job in service holds its residual work across the outage
                ... % (preemptive resume), and downServiceRates runs the server at a degraded
                ... % speed instead of stopping it. Rejected at runtime in slotted mode and
                ... % with time-inhomogeneous service (MAPt/PHt/NHPP).
                'Breakdown', ...
                ... % Queue.addServerType: the engine keeps one pool per server type,
                ... % assigns each job a type from the pools compatible with its class
                ... % and serves it at that pool's own rate, so the pools are an exact
                ... % sample-path feature rather than a flattened nservers. Only the
                ... % JVM engine (common/ldes.jar) implements them -- the native C++
                ... % binary refuses the model by name (ldes_engine_reject), which is
                ... % what makes getLdesRunners fall through to the jar.
                'HeteroServers', ...
                'ReplacementStrategy_RR', 'ReplacementStrategy_FIFO', 'ReplacementStrategy_SFIFO', 'ReplacementStrategy_LRU',...
                'ReplacementStrategy_HLRU','ReplacementStrategy_CLIMB','ReplacementStrategy_QLRU', ...
                ... % c-server stations (sn.nservers) and finite buffers with their
                ... % drop rule (sn.cap/classcap, the 'Buffer' marker above) are
                ... % simulated directly by both engines
                'MultiServer', 'FiniteCapacity'});
        end

        function featSupported = getLNFeatureSet()
            % FEATSUPPORTED = GETLNFEATURESET()
            % What the LDES layered engine (jline.solvers.ldes over a
            % LayeredNetwork) accepts; the mirror of the jar's
            % SolverLDES.getLNFeatureSet, which validates the LQN at run time.
            % Processors serve FCFS, LCFS, SIRO, HOL, PS and INF; a task the
            % same set minus PS (it holds threads, it does not divide them, and
            % the engine refuses a PS task rather than serving it FCFS). Host
            % demands and think times take the renewal families, the counting
            % laws, ME, the correlated MAP/MMPP2/RAP and a trace.
            % ldes_ln_refusal compares an LQN against this set.
            featSupported = SolverFeatureSet;
            featSupported.setTrue({'Host', 'Processor', ...
                'Task', 'Entry', 'Activity', ...
                'SyncCall', 'AsyncCall', ...
                'ActivityPrecedence_PRE_SEQ', 'ActivityPrecedence_POST_SEQ', ...
                'ActivityPrecedence_PRE_AND', 'ActivityPrecedence_POST_AND', ...
                'ActivityPrecedence_PRE_OR', 'ActivityPrecedence_POST_OR', ...
                'SchedStrategy_REF', 'SchedStrategy_FCFS', 'SchedStrategy_PS', 'SchedStrategy_INF', ...
                'SchedStrategy_LCFS', 'SchedStrategy_SIRO', 'SchedStrategy_HOL', ...
                'SetupDelayOff', ...  % SetupTask: threads power off after the delay-off, pay a setup on wake
                'HeteroServers', ...  % Processor.addServerType pools, held concretely (refused on a task)
                'CacheTask', 'ItemEntry', 'Cache', 'ActivityPrecedence_POST_CACHE', ...
                'ReplacementStrategy_RR', 'ReplacementStrategy_FIFO', 'ReplacementStrategy_SFIFO', ...
                'ReplacementStrategy_LRU', 'ReplacementStrategy_HLRU', 'ReplacementStrategy_CLIMB', ...
                'ReplacementStrategy_QLRU', ...
                'Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2', 'Det', 'Uniform', 'Gamma', ...
                'Lognormal', 'Weibull', 'LogLogistic', 'MassAtOrigin', 'Pareto', ...
                'Immediate', ...      % zero host demand: the activity holds no processor at all
                'Geometric', 'Bernoulli', 'Binomial', 'Poisson', ...
                'ME', ...
                'MAP', 'MMPP2', 'RAP', ... % the modulating phase is carried across executions
                'Replayer', 'Trace'});
        end

        function [bool, featSupported] = supports(model)
            % [BOOL, FEATSUPPORTED] = SUPPORTS(MODEL)

            if isa(model, 'LayeredNetwork')
                % LayeredNetwork models are simulated by the LDES layered
                % engine (common/ldes or ldes.jar), which validates the LQN at
                % run time against the set getLNFeatureSet mirrors. This used to
                % answer true unconditionally, so model.help offered 'ldes' on
                % an LQN with a DPS processor or a PS task that the engine then
                % refused; ldes_ln_refusal asks the mirror first.
                bool = isempty(ldes_ln_refusal(model));
                featSupported = SolverLDES.getLNFeatureSet();
                return;
            end

            % Regular Network support
            featUsed = model.getUsedLangFeatures();
            featSupported = SolverLDES.getFeatureSet();
            bool = SolverFeatureSet.supports(featSupported, featUsed);
        end

        function options = defaultOptions()
            % OPTIONS = DEFAULTOPTIONS()

            options = SolverOptions('LDES');
        end

        function commonDir = getLdesCommonDir()
            % COMMONDIR = GETLDESCOMMONDIR()
            % Directory holding common/jline.jar and the optional native
            % ldes binary (C++ since 2026-08-01).
            %
            % RESOLVED FROM THIS CLASS FILE FIRST, not from the Java classpath.
            % javaclasspath('-all') lists the STATIC entries of
            % <prefdir>/javaclasspath.txt ahead of the dynamic ones, and that
            % file typically pins one checkout's jline.jar for every MATLAB
            % session on the machine. Reading the first jline.jar off it
            % therefore sent every worktree session to the MAIN checkout's
            % common/, so a locally rebuilt ldes binary was silently ignored
            % and the run reported the other tree's engine as its own. The
            % location of this file identifies the running installation
            % unambiguously, so it is the primary resolution; the classpath
            % scan remains as the fallback for an install whose layout puts
            % the jar somewhere other than <root>/common.
            commonDir = '';
            % .../matlab/src/solvers/wrappers/LDES/@SolverLDES -> <root> is 6 levels up
            root = fileparts(mfilename('fullpath'));
            for k = 1:6
                root = fileparts(root);
            end
            cand = fullfile(root, 'common');
            if exist(cand, 'dir')
                commonDir = cand;
                return;
            end
            try
                cp = javaclasspath('-all');
            catch
                cp = {};
            end
            for i = 1:numel(cp)
                [pdir, nm, ext] = fileparts(char(cp{i}));
                if strcmpi([nm ext], 'jline.jar')
                    commonDir = pdir;
                    return;
                end
            end
        end

        function m = elfMachine(path)
            % M = ELFMACHINE(PATH)
            % ELF e_machine identifier of a binary (header offset 0x12, 2
            % bytes), or [] if PATH is not a readable ELF file.
            m = [];
            fid = fopen(path, 'r');
            if fid < 0
                return;
            end
            hdr = fread(fid, 20, '*uint8');
            fclose(fid);
            if numel(hdr) < 20
                return;
            end
            % Magic: 0x7F 'E' 'L' 'F'
            if ~(hdr(1) == 127 && hdr(2) == uint8('E') && hdr(3) == uint8('L') && hdr(4) == uint8('F'))
                return;
            end
            % EI_DATA (index 6, 1-based): 1 = little-endian, 2 = big-endian.
            % e_machine is a 2-byte field at offset 0x12 (indices 19,20).
            if hdr(6) == 1
                m = double(hdr(19)) + double(hdr(20)) * 256;
            else
                m = double(hdr(19)) * 256 + double(hdr(20));
            end
        end

        function m = hostElfMachine()
            % M = HOSTELFMACHINE()
            % Expected ELF e_machine for the current MATLAB host CPU, or [] if
            % unknown. MATLAB on Linux ships as glnxa64 (x86-64); glnxaa64
            % (aarch64) is mapped for completeness.
            switch computer('arch')
                case 'glnxa64'
                    m = 62;   % 0x3E EM_X86_64
                case 'glnxaa64'
                    m = 183;  % 0xB7 EM_AARCH64
                otherwise
                    m = [];
            end
        end

        function p = getLdesNativePath()
            % P = GETLDESNATIVEPATH()
            % Path to a runnable native LDES binary (common/ldes), or '' if
            % none is usable. Mirrors the Python-native selection: the native
            % binary is only used on Linux, and a binary whose ELF architecture
            % does not match the host CPU (e.g. an x86-64 build on an aarch64
            % host) is ignored so the caller can fall back to the in-process
            % JLINE (JVM) backend. If host or binary architecture cannot be
            % determined, the binary is used as a best effort.
            p = '';
            if ~(isunix && ~ismac)   % Linux only
                return;
            end
            commonDir = SolverLDES.getLdesCommonDir();
            if isempty(commonDir)
                return;
            end
            cand = fullfile(commonDir, 'ldes');
            if exist(cand, 'file') ~= 2
                return;
            end
            hostm = SolverLDES.hostElfMachine();
            binm = SolverLDES.elfMachine(cand);
            if ~isempty(hostm) && ~isempty(binm) && hostm ~= binm
                return;  % present but built for a different CPU architecture
            end
            if ~SolverLDES.nativeProtocolOk(cand)
                return;  % starts, but predates the wire protocol written here
            end
            p = cand;
        end

        function ok = nativeProtocolOk(path)
            % OK = NATIVEPROTOCOLOK(PATH)
            % True when the native binary reports `ldes --protocol` at or
            % above the level this client requires (kLdesProtocol in
            % cpp/src/cli/ldes_cli.cpp, LDES_PROTOCOL_REQUIRED in the Python
            % client). A binary from before the model reader refused unknown
            % keys reads a newer model.json by dropping the blocks it does not
            % know (globalDependence, serverParallelism, ...) and returns the
            % unscaled model's numbers with no diagnostic; it answers
            % "unknown command" with exit 1, which is how it is recognised and
            % skipped for ldes.jar. Probed once per (path, modification time).
            required = 1;
            persistent cache
            if isempty(cache)
                cache = containers.Map('KeyType','char','ValueType','logical');
            end
            d = dir(path);
            if isempty(d)
                ok = false;
                return;
            end
            key = sprintf('%s|%.10f', path, d(1).datenum);
            if isKey(cache, key)
                ok = cache(key);
                return;
            end
            [rc, out] = system(sprintf('"%s" --protocol 2>/dev/null', path));
            tok = regexp(out, 'ldes-protocol\s+(\d+)', 'tokens', 'once');
            ok = rc == 0 && ~isempty(tok) && str2double(tok{1}) >= required;
            cache(key) = ok;
            if ~ok
                line_warning(mfilename, ['The native LDES engine %s is stale (it does not report ', ...
                    'protocol %d); using ldes.jar instead. Rebuild it with cpp/make.sh -O.'], path, required);
            end
        end

        function runners = getLdesRunners(download)
            % RUNNERS = GETLDESRUNNERS()
            % RUNNERS = GETLDESRUNNERS(DOWNLOAD)
            % Ordered list of command prefixes that run the LDES engine on a
            % "solve ..." argument list, exchanging only JSON. The native C++
            % binary (common/ldes) is tried first for fast startup; the full-JVM
            % "<java> -jar common/ldes.jar" is the fallback (same shaded engine).
            % The JVM fallback is needed because the AOT native binary lacks some
            % reflective/serialization features (e.g. the fork-join MMT transform
            % serializes jline.lang.Model). Returns a cellstr (possibly empty).
            % DOWNLOAD (default false) fetches the published native binary
            % when none on disk is usable (see lineDownloadLdesNative).
            if nargin < 1 || isempty(download)
                download = false;
            end
            runners = {};
            nativePath = SolverLDES.getLdesNativePath();
            if isempty(nativePath) && download
                nativePath = lineDownloadLdesNative(true);
            end
            if ~isempty(nativePath)
                runners{end+1} = sprintf('"%s"', nativePath);
            end
            commonDir = SolverLDES.getLdesCommonDir();
            if ~isempty(commonDir)
                ldesJar = fullfile(commonDir, 'ldes.jar');
                javaExe = SolverLDES.getJavaExe();
                if exist(ldesJar, 'file') == 2 && ~isempty(javaExe)
                    runners{end+1} = sprintf('"%s" -jar "%s"', javaExe, ldesJar);
                elseif ~isempty(javaExe)
                    % jline.jar carries the same engine (jline.cli.LdesCLI; its
                    % manifest main class is LineCLI, so it is started by class
                    % name). Every MATLAB session has it, so a native binary
                    % that fails at run time, a downloaded one included, still
                    % has a JVM engine behind it when ldes.jar is absent.
                    jlineJar = fullfile(commonDir, 'jline.jar');
                    if exist(jlineJar, 'file') ~= 2
                        jlineJar = which('jline.jar');
                    end
                    if ~isempty(jlineJar) && exist(jlineJar, 'file') == 2
                        runners{end+1} = sprintf('"%s" -cp "%s" jline.cli.LdesCLI', javaExe, jlineJar);
                    end
                end
            end
        end

        function javaExe = getJavaExe()
            % JAVAEXE = GETJAVAEXE()
            % Resolve a Java launcher: LINE_JAVA, then JAVA_HOME/bin/java, then
            % the JRE bundled with MATLAB, then "java" on PATH. Returns '' if none
            % is found. One resolver for the whole codebase, so the JMT wrappers
            % and this one agree on which JVM runs.
            javaExe = line_java_exe();
        end

    end
end
