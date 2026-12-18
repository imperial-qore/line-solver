classdef Solvers
    % JAR solver construction and options marshalling (lang='java'), and
    % the bridge's refusals. Part of the JLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function javaUnsupported(solverName, method, reason)
            % JAVAUNSUPPORTED(SOLVERNAME, METHOD, REASON)
            % Refuse a getter this bridge cannot serve, naming the getter and
            % the reason. The twin of CPPLINE.CPPUNSUPPORTED and
            % PYLINE.PYUNSUPPORTED, in the same words: all three bridges refuse
            % alike, so a caller (and the parity harness, which tells a refusal
            % from a crash by the sentence) reads one contract and not three.
            name = char(solverName);
            if strncmpi(name, 'Solver', 6)
                name = name(7:end);
            end
            line_error('LINE:unsupported:Backend', 'JLINE', sprintf(['lang=''java'' cannot serve Solver%s.%s: %s. ' ...
                'Use lang=''matlab'', lang=''cpp'' or lang=''python'' for it.'], name, method, reason));
        end

        function jar_loc = get_jar_location()
            % Get jline.jar location, downloading if necessary.
            % Re-checks on each call, so deleted JAR triggers re-download.
            % Treats lang='java' as a wrapper that auto-downloads jline.jar if absent.
            jar_loc = which('jline.jar');
            if isempty(jar_loc) || ~isfile(jar_loc)
                jar_loc = lineDownloadJAR(false);  % Silent re-download
            end
        end

        function featSupported = getFeatureSet()
            % FEATSUPPORTED = GETFEATURESET()

            featSupported = SolverFeatureSet;
            featSupported.setTrue({'Sink','Source',...
                'ClassSwitch','Delay','DelayStation','Queue',...
                'APH','Coxian','Erlang','Exp','HyperExp',...
                'StatelessClassSwitcher','InfiniteServer','SharedServer','Buffer','Dispatcher',...
                'Server','JobSink','RandomSource','ServiceTunnel',...
                'SchedStrategy_INF','SchedStrategy_PS',...
                'RoutingStrategy_PROB','RoutingStrategy_RAND',...
                'ClosedClass','OpenClass'});
        end

        function [bool, featSupported] = supports(model)
            % [BOOL, FEATSUPPORTED] = SUPPORTS(MODEL)

            featUsed = model.getUsedLangFeatures();
            featSupported = JLINE.getFeatureSet();
            bool = SolverFeatureSet.supports(featSupported, featUsed);
        end


        function solverOptions = parseSolverOptions(solverOptions, options, solverName)
            % SOLVEROPTIONS = PARSESOLVEROPTIONS(SOLVEROPTIONS, OPTIONS, SOLVERNAME)
            % Copy a MATLAB options struct onto a JAR SolverOptions. SOLVERNAME
            % ('MVA', 'LN', ...) selects the MATLAB defaults that config keys are
            % compared against when deciding what crosses (JLINE.applyConfig).
            if nargin < 3
                solverName = '';
            end
            % LAL Composition options carried by SolverMAM.defaultOptions() apply
            % only to native MATLAB LAL lowerings (no JAR Network backend); skip
            % them here so Network lang='java' runs do not warn on every solve.
            lalOnlyOpts = {'lal_max_phases', 'lal_max_states', 'lal_level_agent', ...
                'lal_traffic_method', 'lal_compress_method', 'lal_fit_time', ...
                'lal_fit_tolerance'};
            fn = fieldnames(options);
            fn2 = fieldnames(solverOptions);
            for f = 1:length(fn)
                if any(strcmp(fn{f}, lalOnlyOpts))
                    continue;
                end
                found = 0;
                for j = 1:length(fn2)
                    if strcmp(fn{f}, fn2{j})
                        found = 1;
                        switch fn{f}
                            case 'seed'
                                solverOptions.seed = options.seed;
                            case 'samples'
                                solverOptions.samples = options.samples;
                            case 'confint'
                                % Parse confint - can be a level (0.95) or 0 to disable
                                [confintEnabled, confintLevel] = Solver.parseConfInt(options.confint);
                                if confintEnabled
                                    solverOptions.confint = confintLevel;
                                else
                                    solverOptions.confint = 0;
                                end
                            case 'method'
                                solverOptions.method = options.method;
                            case 'config'
                                if isfield(options.config,'eventcache')
                                    solverOptions.config.eventcache = options.config.eventcache;
                                end
                                if isfield(options.config,'fork_join')
                                    solverOptions.config.fork_join = options.config.fork_join;
                                end
                                if isfield(options.config,'highvar')
                                    solverOptions.config.highvar = options.config.highvar;
                                end
                                if isfield(options.config,'multiserver')
                                    solverOptions.config.multiserver = options.config.multiserver;
                                end
                                if isfield(options.config,'np_priority')
                                    solverOptions.config.np_priority = options.config.np_priority;
                                end
                                if isfield(options.config,'replications') && ~isempty(options.config.replications)
                                    % SolverJMT transient ensemble size (config.replications)
                                    solverOptions.config.replications = java.lang.Integer(int32(options.config.replications));
                                end
                                if isfield(options.config,'warmupfrac') && ~isempty(options.config.warmupfrac)
                                    % SSA warmup discard (mean estimates + CI batch means). An explicit
                                    % 0 crosses too: unset (null) is the JAR's open-model default of 0.2
                                    solverOptions.config.warmupfrac = java.lang.Double(options.config.warmupfrac);
                                end
                                % SolverMAM 'bgchain'. This whitelist is the whole
                                % bridge: a config field not named here is dropped
                                % SILENTLY, so lang='java' would answer the default
                                % while reporting the requested method, which is
                                % indistinguishable from the option having no effect.
                                % SolverMAM 'bgchain'. These three have no declared
                                % field on SolverOptions.Config: they ride its
                                % additionalParams map, which is what the JAR reads
                                % with config.get(name), so they must be PUT rather
                                % than assigned. The map handle needs a TEMPORARY --
                                % MATLAB parses solverOptions.config.put(...) as
                                % nested field indexing on a Java object and fails
                                % with "Dot indexing is not supported", so binding
                                % the Config to a variable first is what makes the
                                % call a method call.
                                % SolverCTMC transient path: a declared field
                                % each, so they are assigned rather than put.
                                if isfield(options.config,'transient_method') && ~isempty(options.config.transient_method)
                                    solverOptions.config.transient_method = options.config.transient_method;
                                end
                                if isfield(options.config,'fau_epsilon') && ~isempty(options.config.fau_epsilon)
                                    solverOptions.config.fau_epsilon = options.config.fau_epsilon;
                                end
                                if isfield(options.config,'fau_delta') && ~isempty(options.config.fau_delta)
                                    solverOptions.config.fau_delta = options.config.fau_delta;
                                end
                                if isfield(options.config,'fau_ngrid') && ~isempty(options.config.fau_ngrid)
                                    solverOptions.config.fau_ngrid = int32(options.config.fau_ngrid);
                                end
                                jconfig = solverOptions.config;
                                if isfield(options.config,'bgaggr') && ~isempty(options.config.bgaggr)
                                    jconfig.put('bgaggr', java.lang.Integer(int32(options.config.bgaggr)));
                                end
                                if isfield(options.config,'bgstates_max') && ~isempty(options.config.bgstates_max)
                                    jconfig.put('bgstates_max', java.lang.Integer(int32(options.config.bgstates_max)));
                                end
                                if isfield(options.config,'qbdphases_max') && ~isempty(options.config.qbdphases_max)
                                    jconfig.put('qbdphases_max', java.lang.Integer(int32(options.config.qbdphases_max)));
                                end
                                % bgenv ('lump' default, or 'full' = the unlumped oracle of
                                % mam_bgchain_envfull) is read by the JAR's Solver_mam_bgchain.
                                if isfield(options.config,'bgenv') && ~isempty(options.config.bgenv)
                                    jconfig.put('bgenv', java.lang.String(char(options.config.bgenv)));
                                end
                                % Every other key crosses by its schema java placement, so none is dropped.
                                JLINE.applyConfig(solverOptions, options.config, solverName, ...
                                    {'eventcache','fork_join','highvar','multiserver','np_priority', ...
                                    'replications','warmupfrac','transient_method','fau_epsilon', ...
                                    'fau_delta','fau_ngrid','bgaggr','bgstates_max','qbdphases_max','bgenv'});
                            case 'verbose'
                                switch options.(fn{f})
                                    case {VerboseLevel.SILENT}
                                        solverOptions.verbose = solverOptions.verbose.SILENT;
                                    case {VerboseLevel.STD}
                                        solverOptions.verbose = solverOptions.verbose.STD;
                                    case {VerboseLevel.DEBUG}
                                        solverOptions.verbose = solverOptions.verbose.DEBUG;
                                end
                            case 'init_sol'
                                solverOptions.(fn{f}) = JLINE.from_line_matrix(options.init_sol);
                            case 'cutoff'
                                if isscalar(options.cutoff)
                                    solverOptions.(fn{f}) = jline.util.matrix.Matrix.singleton(options.cutoff);
                                else
                                    solverOptions.(fn{f}) = JLINE.from_line_matrix(options.cutoff);
                                end
                            case 'odesolvers'
                            case 'rewardIterations'
                                solverOptions.rewardIterations = java.lang.Integer(options.rewardIterations);
                            otherwise
                                solverOptions.(fn{f}) = options.(fn{f});
                        end

                        break;
                    end
                end
                if ~found
                    line_printf('Could not find option %s in the JLINE options.\n', fn{f});
                end
            end
        end

        function applyConfig(solverOptions, config, solverName, handled)
            % APPLYCONFIG(SOLVEROPTIONS, CONFIG, SOLVERNAME, HANDLED)
            % Set every options.config key whose value differs from the MATLAB
            % default on the JAR options, through jline.solvers.ConfigValidator,
            % which places it by the schema java column (typed Config field,
            % additionalParams entry, or an options field such as
            % LDESOptions.numThreads) and refuses what the JAR does not implement.
            % HANDLED names the keys the caller already translated by hand.
            % Internal keys are LINE plumbing the JAR recomputes, so they never cross.
            schema = lineConfigSchema();
            jfields = fieldnames(solverOptions.config);
            keys = fieldnames(config);
            defCfg = [];
            for i = 1:numel(keys)
                nm = keys{i};
                v = config.(nm);
                if any(strcmp(nm, handled)) || ~isKey(schema, nm) || schema(nm).internal || isempty(v)
                    continue
                end
                if ~lineConfigPlaced(schema(nm).java)
                    continue % lineConfigValidate accepted it only at its default
                end
                [d, ~, defCfg] = lineConfigDefault(nm, solverName, defCfg);
                if isequal(v, d)
                    continue
                end
                [~, places] = lineConfigPlaced(schema(nm).java);
                isQualified = all(~cellfun(@isempty, regexp(places, '^option:[A-Za-z]+Options\.', 'once')));
                if isQualified
                    % Only option:<Class>.<f> spellings: a key of another solver's options class.
                    owners = regexprep(places, '^option:([A-Za-z]+)\..*$', '$1');
                    if ~any(cellfun(@(c) isa(solverOptions, ['jline.solvers.' lower(regexprep(c, 'Options$', '')) '.' c]), owners))
                        continue
                    end
                end
                typedField = any(strcmp(nm, jfields)) || any(strcmp(schema(nm).name, jfields));
                jv = JLINE.configValue(v, nm, typedField);
                jline.solvers.ConfigValidator.apply(solverOptions, nm, jv);
            end
        end

        function jv = configValue(v, nm, typed)
            % JV = CONFIGVALUE(V, NM, TYPED)
            % A MATLAB config value in a form ConfigValidator converts. A scalar
            % bound for an untyped additionalParams entry crosses as text, which
            % ConfigValidator reads as the schema default's type (Integer, Double).
            if ischar(v) || isstring(v)
                jv = char(v);
            elseif islogical(v) && isscalar(v)
                jv = java.lang.Boolean(v);
            elseif isnumeric(v) && isscalar(v)
                if typed
                    jv = java.lang.Double(double(v));
                else
                    jv = sprintf('%.17g', double(v));
                end
            elseif isnumeric(v) || islogical(v)
                jv = JLINE.from_line_matrix(double(v));
            elseif iscell(v)
                jv = java.util.ArrayList();
                for k = 1:numel(v)
                    jv.add(JLINE.configValue(v{k}, nm, true));
                end
            elseif isstruct(v) && isscalar(v)
                jv = java.util.HashMap();
                f = fieldnames(v);
                for k = 1:numel(f)
                    jv.put(f{k}, JLINE.configValue(v.(f{k}), nm, true));
                end
            elseif isstruct(v)
                jv = java.util.ArrayList();
                for k = 1:numel(v)
                    jv.add(JLINE.configValue(v(k), nm, true));
                end
            else
                line_error('LINE:unsupported:ConfigKey', 'JLINE', ['options.config.%s holds a %s, ' ...
                    'which has no JAR form, so lang=''java'' cannot carry it. Use lang=''matlab''.'], nm, class(v));
            end
        end

        function [ssa] = SolverSSA(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.SSA);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'SSA');
            end
            jline.util.Maths.setRandomNumbersMatlab(true);
            ssa = jline.solvers.ssa.SolverSSA(network_object, solverOptions);
        end

        function [lqns] = SolverLQNS(network_object, options)
            % A flat Network, solved by the JAR SolverLQNS through its qns methods.
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.LQNS);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'LQNS');
            end
            lqns = jline.solvers.wrappers.lqns.SolverLQNS(network_object, solverOptions);
        end

        function [mam] = SolverMAM(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.MAM);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'MAM');
            end
            mam = jline.solvers.mam.SolverMAM(network_object, solverOptions);
        end

        function [ag] = SolverAG(network_object, options)
            % The agent-based (RCAT) solver. Its options carry the truncation
            % level of an open agent and the execution backend, neither of which
            % SolverOptions('MAM') has, so it builds AGOptions rather than the
            % generic container.
            solverOptions = jline.solvers.ag.AGOptions();
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'AG');
            end
            ag = jline.solvers.ag.SolverAG(network_object, solverOptions);
        end

        function [jmt] = SolverJMT(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.JMT);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'JMT');
            end
            jmt = jline.solvers.wrappers.jmt.SolverJMT(network_object, solverOptions);
        end

        function [ctmc] = SolverCTMC(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.CTMC);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'CTMC');
            end
            ctmc = jline.solvers.ctmc.SolverCTMC(network_object,solverOptions);
        end

        function [infGen, eventFilt, syncInfo, stateSpace, nodeStateSpace] = getSymbolicGenerator(ctmc, invertSymbol)
            % [INFGEN, EVENTFILT, SYNCINFO, STATESPACE, NODESTATESPACE] = GETSYMBOLICGENERATOR(CTMC, INVERTSYMBOL)
            % Symbolic infinitesimal generator of a JLINE SolverCTMC object, with
            % each event filtration normalized by its minimum positive rate and
            % scaled by a symbolic variable x1..xE, as in the native
            % SolverCTMC.getSymbolicGenerator. Coefficient matrices are computed
            % by the JAR; symbolic objects are rebuilt with the Symbolic Toolbox.
            if nargin<2
                invertSymbol = false;
            end
            if ~exist('sym')
                line_error('LINE:external:SymbolicToolbox', 'JLINE','This method requires MATLAB''s Symbolic Toolbox.');
            end
            res = ctmc.getSymbolicGenerator(invertSymbol);
            stateSpace = JLINE.from_jline_matrix(res.stateSpace);
            n = size(stateSpace,1);
            nEvents = res.eventFilt.size();
            infGen = sym(zeros(n));
            eventFilt = cell(1, nEvents);
            for e = 1:nEvents
                symName = res.symbols.get(e-1);
                if ~isempty(symName)
                    Fe = JLINE.from_jline_matrix(res.eventFilt.get(e-1));
                    if invertSymbol
                        eventFilt{e} = Fe / sym(char(symName),'real');
                    else
                        eventFilt{e} = Fe * sym(char(symName),'real');
                    end
                    infGen = infGen + eventFilt{e};
                end
            end
            infGen = ctmc_makeinfgen(infGen);
            syncInfo = res.syncInfo;
            nodeStateSpace = cell(1, res.nodeStateSpace.size());
            for i = 1:res.nodeStateSpace.size()
                nodeStateSpace{i} = JLINE.from_jline_matrix(res.nodeStateSpace.get(i-1));
            end
        end

        function [fluid] = SolverFluid(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.FLUID);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'Fluid');
            end
            fluid = jline.solvers.fluid.SolverFluid(network_object, solverOptions);
        end

        function [QN, UN, RN, TN, CN, XN, t, QNt, UNt, TNt, xvec] = runFluidAnalyzer(network, options)
            % RUNFLUIDANALYZER Run JLINE fluid analyzer and return results
            %
            % [QN, UN, RN, TN, CN, XN, T, QNT, UNT, TNT, XVEC] = JLINE.runFluidAnalyzer(NETWORK, OPTIONS)
            %
            % Runs the JLINE fluid solver on the given network and converts
            % results back to MATLAB data structures.
            %
            % Input:
            %   network - LINE Network model
            %   options - Solver options structure with fields:
            %             .method - solver method
            %             .stiff  - use stiff ODE solver
            %
            % Output:
            %   QN, UN, RN, TN - Steady-state metrics [M x K]
            %   CN, XN         - System metrics [1 x K]
            %   t              - Time vector [Tmax x 1]
            %   QNt, UNt, TNt  - Transient metrics {M x K} cells
            %   xvec           - State vector structure

            jmodel = LINE2JLINE(network);
            jsolver = JLINE.SolverFluid(jmodel);
            import jline.solvers.fluid.*;

            jsolver.options.method = options.method;
            jsolver.options.stiff = options.stiff;
            result = jsolver.runMethodSpecificAnalyzerViaLINE();

            % Convert JLINE result to MATLAB data structures
            M = jmodel.getNumberOfStatefulNodes();
            K = jmodel.getNumberOfClasses();

            QN = NaN * zeros(M, K);
            UN = NaN * zeros(M, K);
            RN = NaN * zeros(M, K);
            TN = NaN * zeros(M, K);
            CN = NaN * zeros(1, K);
            XN = NaN * zeros(1, K);

            QNt = cell(M, K);
            UNt = cell(M, K);
            TNt = cell(M, K);

            Tmax = result.t.length();
            t = NaN * zeros(Tmax, 1);

            for ist = 1:M
                for jst = 1:K
                    QN(ist, jst) = result.QN.get(ist-1, jst-1);
                    UN(ist, jst) = result.UN.get(ist-1, jst-1);
                    RN(ist, jst) = result.RN.get(ist-1, jst-1);
                    TN(ist, jst) = result.TN.get(ist-1, jst-1);
                end
            end

            for jst = 1:K
                CN(1, jst) = result.CN.get(0, jst-1);
                XN(1, jst) = result.XN.get(0, jst-1);
            end

            for ist = 1:M
                for jst = 1:K
                    for p = 1:Tmax
                        QNt{ist, jst}(p, 1) = result.QNt(ist, jst).get(p-1, 0);
                        UNt{ist, jst}(p, 1) = result.UNt(ist, jst).get(p-1, 0);
                        TNt{ist, jst}(p, 1) = result.TNt(ist, jst).get(p-1, 0);
                    end
                end
            end

            for p = 1:Tmax
                t(p, 1) = result.t.get(p-1, 0);
            end

            % JLINE does not return odeStateVec
            xvec.odeStateVec = [];
            xvec.sn = network;
        end

        function [ldes] = SolverLDES(network_object, options)
            % Create LDES-specific options object
            ldesOptions = jline.solvers.ldes.LDESOptions();
            if nargin>1
                % Copy standard options
                ldesOptions.samples = options.samples;
                ldesOptions.seed = options.seed;
                % Java backend silenced at SILENT/STD to avoid duplicating the MATLAB summary lines -- see _kb/12-interfaces-and-docs.md
                if isfield(options, 'verbose')
                    switch options.verbose
                        case {VerboseLevel.DEBUG}
                            ldesOptions.verbose = ldesOptions.verbose.DEBUG;
                        otherwise
                            ldesOptions.verbose = ldesOptions.verbose.SILENT;
                    end
                end
                % Parse confint
                [confintEnabled, confintLevel] = Solver.parseConfInt(options.confint);
                if confintEnabled
                    ldesOptions.confint = confintLevel;
                else
                    ldesOptions.confint = 0;
                end
                % Wall-clock budget: cooperative per replication, and the
                % pool bound of the parallel analyzer (600s when unset)
                if isfield(options, 'timeout') && ~isempty(options.timeout) ...
                        && isfinite(options.timeout) && options.timeout > 0
                    ldesOptions.timeout = options.timeout;
                end
                % Pass timespan for transient analysis
                if isfield(options, 'timespan') && length(options.timespan) >= 2
                    ldesOptions.timespan = options.timespan;
                end
                % Warm-start initial placement (station-major vector, e.g. set
                % by @SolverLDES/initFromSolver from an auxiliary solver)
                if isfield(options, 'init_sol') && ~isempty(options.init_sol)
                    ldesOptions.init_sol = JLINE.from_line_matrix(options.init_sol);
                end
                % Pass LDES-specific options if configured
                if isfield(options, 'config')
                    % Transient detection options
                    if isfield(options.config, 'tranfilter')
                        ldesOptions.tranfilter = options.config.tranfilter;
                    end
                    if isfield(options.config, 'mserbatch')
                        ldesOptions.mserbatch = options.config.mserbatch;
                    end
                    if isfield(options.config, 'warmupfrac')
                        ldesOptions.warmupfrac = options.config.warmupfrac;
                    end
                    if isfield(options.config, 'tranobs') && ~isempty(options.config.tranobs)
                        ldesOptions.tranobs = round(options.config.tranobs);
                    end
                    % Confidence interval options
                    if isfield(options.config, 'cimethod')
                        ldesOptions.cimethod = options.config.cimethod;
                    end
                    if isfield(options.config, 'obmoverlap')
                        ldesOptions.obmoverlap = options.config.obmoverlap;
                    end
                    if isfield(options.config, 'ciminbatch')
                        ldesOptions.ciminbatch = options.config.ciminbatch;
                    end
                    if isfield(options.config, 'ciminobs')
                        ldesOptions.ciminobs = options.config.ciminobs;
                    end
                    if isfield(options.config, 'spectralLowFreqFrac')
                        ldesOptions.spectralLowFreqFrac = options.config.spectralLowFreqFrac;
                    end
                    % Convergence options
                    if isfield(options.config, 'cnvgon')
                        ldesOptions.cnvgon = options.config.cnvgon;
                    end
                    if isfield(options.config, 'cnvgtol')
                        ldesOptions.cnvgtol = options.config.cnvgtol;
                    end
                    if isfield(options.config, 'cnvgbatch')
                        ldesOptions.cnvgbatch = options.config.cnvgbatch;
                    end
                    if isfield(options.config, 'cnvgchk')
                        ldesOptions.cnvgchk = options.config.cnvgchk;
                    end
                    % Every other key crosses by its schema java placement, so none is dropped.
                    JLINE.applyConfig(ldesOptions, options.config, 'LDES', ...
                        {'tranfilter','mserbatch','warmupfrac','tranobs','cimethod','obmoverlap', ...
                        'ciminbatch','ciminobs','spectralLowFreqFrac','cnvgon','cnvgtol','cnvgbatch','cnvgchk'});
                end
            end
            ldes = jline.solvers.ldes.SolverLDES(network_object, ldesOptions);
        end

        function [mva] = SolverMVA(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.MVA);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'MVA');
            end
            mva = jline.solvers.mva.SolverMVA(network_object, solverOptions);
        end

        function [ba] = SolverBA(network_object, options)
            solverOptions = jline.solvers.ba.SolverBA.defaultOptions();
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'BA');
            end
            ba = jline.solvers.ba.SolverBA(network_object, solverOptions);
        end

        function [nc] = SolverNC(network_object, options)
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.NC);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'NC');
            end
            nc = jline.solvers.nc.SolverNC(network_object, solverOptions);
        end

        function [auto] = SolverAuto(network_object, options)
            solverOptions = jline.solvers.auto.AUTOptions();
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'AUTO');
                % AUTO carries its selection token in options.method, while the
                % JAR keeps it in selectionMethod; without this it stays default.
                if isfield(options,'method') && ~isempty(options.method)
                    solverOptions.selectionMethod = options.method;
                end
            end
            auto = jline.solvers.auto.SolverAUTO(network_object, solverOptions);
        end

        function streamOpts = StreamingOptions(varargin)
            % STREAMINGOPTIONS Create Java StreamingOptions for SSA/LDES stream() method
            %
            % @brief Creates StreamingOptions for streaming simulation metrics
            %
            % @param varargin Name-value pairs for options:
            %   'transport' - 'http' (recommended) or 'grpc' (default: 'http')
            %   'endpoint' - Receiver endpoint (default: 'localhost:8080/metrics' for HTTP)
            %   'mode' - 'sampled' or 'time_window' (default: 'sampled')
            %   'sampleFrequency' - Push every N events in sampled mode (default: 100)
            %   'timeWindowSeconds' - Window duration in time_window mode (default: 1.0)
            %   'serviceName' - Service identifier (default: 'line-stream')
            %   'includeQueueLength' - Include queue length metrics (default: true)
            %   'includeUtilization' - Include utilization metrics (default: true)
            %   'includeThroughput' - Include throughput metrics (default: true)
            %   'includeResponseTime' - Include response time metrics (default: true)
            %   'includeArrivalRate' - Include arrival rate metrics (default: true)
            %
            % @return streamOpts Java StreamingOptions object
            %
            % Example:
            % @code
            % streamOpts = JLINE.StreamingOptions('transport', 'http', 'sampleFrequency', 50);
            % @endcode

            streamOpts = jline.streaming.StreamingOptions();

            % Parse optional arguments
            p = inputParser;
            addParameter(p, 'transport', 'http', @ischar);
            addParameter(p, 'endpoint', '', @ischar);  % Empty means use default for transport
            addParameter(p, 'mode', 'sampled', @ischar);
            addParameter(p, 'sampleFrequency', 100, @isnumeric);
            addParameter(p, 'timeWindowSeconds', 1.0, @isnumeric);
            addParameter(p, 'serviceName', 'line-stream', @ischar);
            addParameter(p, 'includeQueueLength', true, @islogical);
            addParameter(p, 'includeUtilization', true, @islogical);
            addParameter(p, 'includeThroughput', true, @islogical);
            addParameter(p, 'includeResponseTime', true, @islogical);
            addParameter(p, 'includeArrivalRate', true, @islogical);
            parse(p, varargin{:});

            % Set transport type
            transportTypes = javaMethod('values', 'jline.streaming.StreamingOptions$TransportType');
            switch lower(p.Results.transport)
                case 'http'
                    streamOpts.transport = transportTypes(1);  % HTTP
                case 'grpc'
                    streamOpts.transport = transportTypes(2);  % GRPC
                otherwise
                    streamOpts.transport = transportTypes(1);  % Default to HTTP
            end

            % Set endpoint (use provided or default based on transport)
            if ~isempty(p.Results.endpoint)
                streamOpts.endpoint = p.Results.endpoint;
            end
            % If empty, StreamingOptions uses its default for the transport type

            % Set mode
            streamModes = javaMethod('values', 'jline.streaming.StreamingOptions$StreamMode');
            switch lower(p.Results.mode)
                case 'sampled'
                    streamOpts.mode = streamModes(1);  % SAMPLED
                case 'time_window'
                    streamOpts.mode = streamModes(2);  % TIME_WINDOW
                otherwise
                    streamOpts.mode = streamModes(1);  % Default to SAMPLED
            end

            % Set other options
            streamOpts.sampleFrequency = p.Results.sampleFrequency;
            streamOpts.timeWindowSeconds = p.Results.timeWindowSeconds;
            streamOpts.serviceName = p.Results.serviceName;
            streamOpts.includeQueueLength = p.Results.includeQueueLength;
            streamOpts.includeUtilization = p.Results.includeUtilization;
            streamOpts.includeThroughput = p.Results.includeThroughput;
            streamOpts.includeResponseTime = p.Results.includeResponseTime;
            streamOpts.includeArrivalRate = p.Results.includeArrivalRate;
        end

        function [ln] = SolverLN(layered_network_object, options, layerSolverType)
            % LN = SOLVERLN(LAYERED_NETWORK_OBJECT, OPTIONS, LAYERSOLVERTYPE)
            %
            % LAYERSOLVERTYPE is the JAR SolverType of the LAYER solvers the
            % caller asked for. Without it the JAR falls back to its own
            % DefaultSolverFactory, which is SolverMVA at every layer, so
            % LN(model, @(l)NC(l,...)) under lang='java' silently answered with
            % MVA layers -- the same defect the python bridge carries a fix for
            % in PYLINE.SolverLN. The layer solver is what the fixed point is a
            % fixed point OF, so substituting one answers a different question.
            solverOptions = jline.solvers.SolverOptions(jline.lang.constant.SolverType.LN);
            if nargin>1
                solverOptions = JLINE.parseSolverOptions(solverOptions, options, 'LN');
            end
            if nargin<3 || isempty(layerSolverType)
                ln = jline.solvers.ln.SolverLN(layered_network_object, solverOptions);
            else
                ln = jline.solvers.ln.SolverLN(layered_network_object, layerSolverType, solverOptions);
            end
        end

        function layerSolverType = lnLayerSolverType(solver)
            % LAYERSOLVERTYPE = LNLAYERSOLVERTYPE(SOLVER)
            % Resolve the JAR SolverType of the layer solver a MATLAB SolverLN
            % was built with, refusing anything the JAR has no layer factory
            % for. Empty means "no factory recorded", i.e. the caller kept the
            % default and the JAR may keep its own. The factory is probed on a
            % throwaway network, the same resolution CPPLINE.lnLayerSolver and
            % PYLINE.lnLayerSolverName perform: under lang='java' no MATLAB
            % layer is constructed, so there is no self.solvers to read it off.
            layerSolverType = [];
            if ~isprop(solver, 'solverFactory') || isempty(solver.solverFactory) || ...
                    ~isa(solver.solverFactory, 'function_handle')
                return
            end
            name = class(solver.solverFactory(CPPLINE.probeNetwork()));
            short = upper(name);
            if strncmp(short, 'SOLVER', 6)
                short = short(7:end);
            end
            switch short
                case 'MVA'
                    layerSolverType = jline.lang.constant.SolverType.MVA;
                case {'NC', 'COMOM'}
                    layerSolverType = jline.lang.constant.SolverType.NC;
                case {'FLD', 'FLUID'}
                    layerSolverType = jline.lang.constant.SolverType.FLUID;
                case 'CTMC'
                    layerSolverType = jline.lang.constant.SolverType.CTMC;
                case 'MAM'
                    layerSolverType = jline.lang.constant.SolverType.MAM;
                case 'SSA'
                    layerSolverType = jline.lang.constant.SolverType.SSA;
                case 'JMT'
                    layerSolverType = jline.lang.constant.SolverType.JMT;
                case 'LQNS'
                    layerSolverType = jline.lang.constant.SolverType.LQNS;
                case 'AUTO'
                    layerSolverType = jline.lang.constant.SolverType.AUTO;
                otherwise
                    line_error('LINE:unsupported:Backend', 'JLINE', sprintf(['lang=''java'' runs the LQN layers under ' ...
                        'SolverAUTO, SolverCTMC, SolverFluid, SolverJMT, SolverMAM, SolverMVA, ' ...
                        'SolverNC, SolverLQNS or SolverSSA; this SolverLN builds a ''%s'' layer ' ...
                        'solver, which the JAR has no layer factory for. Solve it with ' ...
                        'lang=''matlab'', or build the SolverLN with one of those layer ' ...
                        'factories.'], name));
            end
        end

    end
end
