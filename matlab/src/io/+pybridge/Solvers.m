classdef Solvers
    % Native solver construction, options marshalling, the interpreter
    % checks and the bridge's refusals. Part of the PYLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function pyopts = parseSolverOptions(options, solverName)
            % PARSESOLVEROPTIONS  MATLAB options struct -> native solver kwargs.
            % The native SolverXOptions constructors have per-solver parameter
            % lists, so build a candidate native-name->value map and forward
            % only the keys the target options class accepts.
            accepted = PYLINE.acceptedKwargs(solverName);

            cand = {}; % {nativeName, value} pairs
            % THE METHOD NAMES THE ALGORITHM, so it can never be defaulted
            % silently. Every solver reached through PYLINE.Solver already
            % carries it POSITIONALLY, so it is offered as a kwarg only to the
            % constructors that take no positional method -- SolverLN, whose
            % options were reaching the native side with 'method' stripped, so
            % lqn_moment3's `lnoptions2.method='moment3'` selected the DEFAULT
            % layered engine. Listing 'method' in acceptedKwargs for a solver
            % that also takes it positionally would pass it twice.
            if isfield(options, 'method') && ~isempty(options.method)
                cand = [cand, {'method', char(options.method)}];
            end
            if isfield(options, 'tol') && ~isempty(options.tol)
                cand = [cand, {'tol', options.tol}];
            end
            if isfield(options, 'iter_tol') && ~isempty(options.iter_tol)
                cand = [cand, {'iter_tol', options.iter_tol}];
            end
            if isfield(options, 'iter_max') && ~isempty(options.iter_max)
                % Different options classes name this max_iter vs iter_max.
                cand = [cand, {'max_iter', int32(options.iter_max), ...
                    'iter_max', int32(options.iter_max)}];
            end
            if isfield(options, 'seed') && ~isempty(options.seed)
                cand = [cand, {'seed', int32(options.seed)}];
            end
            % THE AMVA WARM START IS PART OF THE ANSWER, not a speed knob.
            % SolverLN reseeds every layer's MVA with the previous iteration's
            % chain queue lengths (SolverLN/analyze); dropping it made each
            % bridged layer restart cold, and the two fixed points parted
            % company from the third LN iteration (tut11_lqn_basics:
            % DBProcessor Util 0.994 native vs 0.830 through this bridge).
            if isfield(options, 'init_sol') && ~isempty(options.init_sol) ...
                    && isnumeric(options.init_sol)
                cand = [cand, {'init_sol', PYLINE.from_line_matrix(options.init_sol)}];
            end
            % A cutoff may be per station-class, not scalar: options.cutoff is a
            % (nstations x nclasses) matrix on models that truncate each queue
            % separately, and the native side reads either shape.
            if isfield(options, 'cutoff') && ~isempty(options.cutoff) ...
                    && all(isfinite(options.cutoff(:)))
                if isscalar(options.cutoff)
                    cand = [cand, {'cutoff', int32(options.cutoff)}];
                else
                    cand = [cand, {'cutoff', PYLINE.from_line_matrix(options.cutoff)}];
                end
            end
            if isfield(options, 'samples') && ~isempty(options.samples)
                cand = [cand, {'samples', int32(options.samples)}];
            end
            % THE TRANSIENT HORIZON IS PART OF THE ANSWER for every solver that
            % integrates one: a stage of a random environment is read over its
            % sojourn, so a stage solver given the default horizon instead of
            % the caller's answers a different question (see getEnvAvg).
            %
            % BUT AN INFINITE START IS A SENTINEL, NOT A HORIZON. MATLAB spells
            % "solve for the steady state" as timespan(1) = Inf -- it is what
            % every runAnalyzer tests with isinf(options.timespan(1)) -- and
            % Solver.defaultOptions carries [Inf,Inf]. Forwarded literally, the
            % native side reads it as a transient over a degenerate interval and
            % integrates nothing: init_state_ps, whose FLD is built from the
            % GENERIC defaults, came back with the uniform split QLen
            % [1.5 0.5 1.5 0.5] and Tput 4.5 against ArvR 1.8615 -- values that
            % do not even balance -- instead of QLen(1) = 0.33559. Reproduced in
            % native python with no bridge: absent, [0,Inf] and [0,1000] all give
            % 0.33559 and only [Inf,Inf] degenerates. A FINITE start is a real
            % transient request and still crosses, which is what the random
            % environment's per-stage [0,1e3] needs.
            if isfield(options, 'timespan') && numel(options.timespan) == 2 ...
                    && isfinite(options.timespan(1))
                cand = [cand, {'timespan', py.list({double(options.timespan(1)), ...
                    double(options.timespan(2))})}];
            end
            % Subprocess controls of the simulator wrappers. keep governs
            % whether the working directory survives the run, timeout the
            % child's deadline; Inf crosses as float('inf'), which is the
            % native default and means "wait".
            % The ODE integrator's own settings. `stiff` selects the stiff
            % solver and is TRUE by default, so a caller turning it off
            % (renv_threestages_repairmen) was being given the stiff one
            % anyway; `timestep` pins a fixed transient grid, and a transient
            % read on a different grid is a different set of points.
            if isfield(options, 'stiff') && ~isempty(options.stiff) ...
                    && (islogical(options.stiff) || isnumeric(options.stiff))
                cand = [cand, {'stiff', logical(options.stiff)}];
            end
            if isfield(options, 'timestep') && ~isempty(options.timestep) ...
                    && isnumeric(options.timestep) && isscalar(options.timestep)
                cand = [cand, {'timestep', double(options.timestep)}];
            end
            if isfield(options, 'keep') && ~isempty(options.keep) ...
                    && (islogical(options.keep) || isnumeric(options.keep))
                cand = [cand, {'keep', logical(options.keep)}];
            end
            if isfield(options, 'timeout') && ~isempty(options.timeout) ...
                    && isnumeric(options.timeout) && isscalar(options.timeout)
                cand = [cand, {'timeout', double(options.timeout)}];
            end
            % options.config CROSSES BY ITS SCHEMA PLACEMENT (lineConfigSchema,
            % python column), because the two codebases ported one design and
            % read the same key names ('multiserver', 'interlocking',
            % 'map_env_method', ...). Dropping config substituted an
            % APPROXIMATION silently: MVA(model, config.multiserver='softmin') on
            % cqn_repairmen_multi answers QLen 2.4671 at the Delay in MATLAB and
            % 1.7794 when it was dropped. A key placed 'config' rides the
            % config= dict (or, for a class that declares no config, the kwarg
            % of the same name); 'option:<f>' is LIFTED to kwarg f, which is how
            % native FLD reads pstar and native SSA nreplicas; '' is not sent,
            % lineConfigValidate having already refused a non-default value.
            % Only entries a py.dict can hold travel: a function handle, struct
            % or array has no dict form, so a NON-DEFAULT one is refused rather
            % than left behind, and an internal key (LINE recomputes it on the
            % native side) is left behind as before.
            cfgCrossed = {};
            explicit = {};
            if isfield(options, 'config') && isstruct(options.config) ...
                    && isscalar(options.config)
                schema = lineConfigSchema();
                hasConfig = any(strcmp('config', accepted));
                cfgPairs = {};
                defCfg = [];
                noForm = {};
                cfgFields = fieldnames(options.config);
                for ci = 1:numel(cfgFields)
                    nm = cfgFields{ci};
                    cval = options.config.(nm);
                    internal = false;
                    if isKey(schema, nm)
                        [~, places] = lineConfigPlaced(schema(nm).python);
                        internal = schema(nm).internal;
                    else
                        % Not a schema key: only a direct write to solver.options reaches here.
                        places = {'config'};
                    end
                    if isempty(places)
                        continue
                    end
                    if ischar(cval) || isstring(cval)
                        pyval = char(cval);
                    elseif (isnumeric(cval) || islogical(cval)) && isscalar(cval)
                        pyval = cval;
                    else
                        pyval = [];
                    end
                    [d, ~, defCfg] = lineConfigDefault(nm, solverName, defCfg);
                    nondefault = ~isempty(cval) && ~isequal(cval, d);
                    if isempty(pyval) && ~ischar(pyval)
                        if nondefault && ~internal
                            noForm{end+1} = nm; %#ok<AGROW>
                        end
                        continue
                    end
                    crossed = false;
                    if any(strcmp(places, 'config'))
                        cfgPairs = [cfgPairs, {nm, pyval}]; %#ok<AGROW>
                        crossed = hasConfig;
                        if ~hasConfig
                            % A class with no config= reads the key as its own field.
                            cand = [cand, {nm, pyval}]; %#ok<AGROW>
                            if nondefault
                                explicit{end+1} = nm; %#ok<AGROW>
                            end
                        end
                    end
                    for pk = 1:numel(places)
                        if strncmp(places{pk}, 'option:', 7)
                            kw = places{pk}(8:end);
                            if isnumeric(pyval) && ~islogical(pyval)
                                pyval = double(pyval);
                            end
                            cand = [cand, {kw, pyval}]; %#ok<AGROW>
                            if nondefault && ~crossed
                                explicit{end+1} = kw; %#ok<AGROW>
                            end
                        end
                    end
                end
                if ~isempty(noForm)
                    line_error('LINE:unsupported:ConfigKey', 'PYLINE', sprintf(['PYLINE (lang=''python'') ' ...
                        'cannot carry options.config.%s to %s: the value has no Python dict form ' ...
                        '(only strings and scalars cross). Use lang=''matlab''.'], ...
                        strjoin(noForm, ', options.config.'), char(solverName)));
                end
                if ~isempty(cfgPairs)
                    if hasConfig
                        cand = [cand, {'config', py.dict(pyargs(cfgPairs{:}))}];
                    end
                    cfgCrossed = cfgPairs(1:2:end);
                end
            end
            % JMT'S TRANSIENT ENSEMBLE. Native SolverJMTOptions declares no config and no timespan: the
            % ensemble size is the top-level `replications` and the horizon is max_simulated_time, which
            % is what MATLAB's runAnalyzer sets from timespan(2). Scoped to JMT, since a solver whose
            % native class lacks the field would refuse the lifted name.
            if strcmp(PYLINE.canonicalSolverName(solverName), 'SolverJMT')
                if isfield(options, 'config') && isstruct(options.config) && isscalar(options.config) ...
                        && isfield(options.config, 'replications') && ~isempty(options.config.replications)
                    cand = [cand, {'replications', int32(options.config.replications)}];
                elseif isfield(options, 'replications') && ~isempty(options.replications)
                    cand = [cand, {'replications', int32(options.replications)}];
                end
                if isfield(options, 'timespan') && numel(options.timespan) == 2 ...
                        && isfinite(options.timespan(2))
                    cand = [cand, {'max_simulated_time', double(options.timespan(2))}];
                end
            end
            % The simulator's event budget and confidence level. options.events
            % is NaN when unset, which means "use samples" and must not cross as
            % a NaN budget; options.confint is false, true (95%) or the level.
            if isfield(options, 'events') && ~isempty(options.events) ...
                    && isnumeric(options.events) && isscalar(options.events) ...
                    && isfinite(options.events)
                cand = [cand, {'events', int32(options.events)}];
                explicit{end+1} = 'events';
            end
            % THE REQUEST IS `confint`, not `confidence_level`. The native
            % simulators (SolverSSA, SolverJMT) form their half-widths only when
            % their own `confint` field is set (parse_confint, as MATLAB's
            % Solver.parseConfInt); `confidence_level` alone reached SSA as a
            % level with intervals off, and JMT, which declares no such field,
            % refused it. So `confint` crosses as the caller set it and is the
            % explicit request; `confidence_level` rides along only where the
            % class declares it.
            if isfield(options, 'confint') && ~isempty(options.confint)
                if islogical(options.confint)
                    if options.confint
                        cand = [cand, {'confint', true, 'confidence_level', 0.95}];
                        explicit{end+1} = 'confint';
                    end
                elseif isnumeric(options.confint) && isscalar(options.confint) ...
                        && options.confint > 0 && options.confint < 1
                    cand = [cand, {'confint', double(options.confint), ...
                        'confidence_level', double(options.confint)}];
                    explicit{end+1} = 'confint';
                end
            end
            % VERBOSITY IS THE CALLER'S, not a constant. It was pinned to false
            % here, so a caller raising it saw nothing and a caller who had
            % silenced a noisy solver could not tell the bridge from the native
            % run. VerboseLevel is an integer level (SILENT=0), so anything
            % above SILENT is verbose.
            cand = [cand, {'verbose', PYLINE.verboseFlag(options)}];

            % AN ENTRY THAT CROSSED INSIDE `config` HAS CROSSED. The lift above
            % exists for the native classes that read a config key as a
            % top-level field, and it is the only route when the class declares
            % no `config` at all. Where the class DOES declare one, the whole
            % dict already carries the key and the failed lift is a second route
            % that was never needed: refusing there rejected every M2P row of a
            % solver whose MATLAB defaults set config.hide_immediate (54 rows of
            % the 2026-08-14 parity-static run), an AMBIENT default the comment
            % below already says must not be refused over.
            crossedInConfig = any(strcmp('config', accepted));
            args = {};
            unroutable = {};
            for i = 1:2:numel(cand)
                if any(strcmp(cand{i}, accepted))
                    args = [args, {cand{i}, cand{i+1}}]; %#ok<AGROW>
                elseif any(strcmp(cand{i}, explicit))
                    if crossedInConfig && any(strcmp(cand{i}, cfgCrossed))
                        continue;
                    end
                    unroutable{end+1} = cand{i}; %#ok<AGROW>
                end
            end
            if ~isempty(unroutable)
                % A DROPPED OPTION ANSWERS A DIFFERENT QUESTION UNDER THE SAME
                % NAME. Saying so beats running the default silently. Only a
                % field the caller NAMED reaches here; the ambient defaults
                % MATLAB fills in for every solver are still dropped quietly,
                % since they were never a request.
                line_error('LINE:unsupported:Backend', 'PYLINE', sprintf(['PYLINE (lang=''python'') cannot forward %s ' ...
                    'to %s: the native options class declares no such field. Remove the ' ...
                    'option, or add it to the native %sOptions dataclass.'], ...
                    strjoin(unique(unroutable), ', '), char(solverName), char(solverName)));
            end
            pyopts = pyargs(args{:});
        end

        function flag = verboseFlag(options)
            % VERBOSEFLAG  options.verbose (VerboseLevel or logical) -> logical.
            flag = false;
            if ~isfield(options, 'verbose') || isempty(options.verbose)
                return
            end
            v = options.verbose;
            if islogical(v)
                flag = any(v(:));
            elseif isnumeric(v)
                flag = any(v(:) > VerboseLevel.SILENT);
            end
        end

        function name = canonicalSolverName(solverName)
            % CANONICALSOLVERNAME  Short alias class -> canonical Solver* name.
            % `class(FLD(model))` is 'FLD', not 'SolverFluid': the short classes
            % SUBCLASS the canonical ones, so anything keyed on class() must
            % canonicalize first or a perfectly valid solver reads as unported.
            name = char(solverName);
            switch name
                case {'FLD','Fluid','SolverFLD'}
                    name = 'SolverFluid';
                case 'CTMC'
                    name = 'SolverCTMC';
                case 'MVA'
                    name = 'SolverMVA';
                case 'NC'
                    name = 'SolverNC';
                case 'MAM'
                    name = 'SolverMAM';
                case {'AG','SolverAG'}
                    name = 'SolverAG';
                case 'SSA'
                    name = 'SolverSSA';
                case 'JMT'
                    name = 'SolverJMT';
                case 'BA'
                    name = 'SolverBA';
                case {'AUTO','SolverAuto'}
                    name = 'SolverAUTO';
            end
        end

        function names = acceptedKwargs(solverName)
            % ACCEPTEDKWARGS  Native SolverXOptions constructor parameter names.
            %
            % READ OFF THE NATIVE DATACLASS, not transcribed. A hand-kept list
            % drifts the moment a native option is added or renamed, and the
            % failure is silent: the field is dropped and the default answers
            % under the caller's name. dataclasses.fields is the same source
            % the constructor itself uses, so the two cannot disagree.
            canon = PYLINE.canonicalSolverName(solverName);
            [modName, clsName] = PYLINE.nativeOptionsClass(canon);
            if isempty(clsName)
                % NOT a silent {'verbose'}. Falling through here means a
                % solver was bridged without stating which of its options
                % survive the crossing, and the default answer to that must
                % be "say so", not "drop them all" -- that default is what
                % let SolverLN reach the native side carrying nothing but
                % verbose. Mirrors CPPLINE's carry-or-refuse policy.
                line_error('LINE:unsupported:Backend', 'PYLINE', sprintf(['PYLINE (lang=''python'') has no option ' ...
                    'class for %s, so its options cannot be forwarded. Add a case to ' ...
                    'PYLINE.nativeOptionsClass naming the native %sOptions class.'], ...
                    char(solverName), char(solverName)));
            end
            PYLINE.assertPythonReady();
            dc = py.importlib.import_module('dataclasses');
            mod = py.importlib.import_module(modName);
            cls = py.getattr(mod, clsName);
            flds = cell(dc.fields(cls));
            names = cell(1, numel(flds));
            for i = 1:numel(flds)
                names{i} = char(flds{i}.name);
            end
            % Names that must never be forwarded as kwargs:
            %  - 'method' is POSITIONAL for every solver PYLINE.Solver builds;
            %    listing it here would pass it twice. SolverLN is the one
            %    constructor that takes no positional method, so it keeps it.
            %  - 'lang' and 'arith' select the backend of the NATIVE solver.
            %    Forwarding MATLAB's lang='python' into them would ask the
            %    native side to re-dispatch, which is the bridge's own job.
            drop = {'lang','arith'};
            if ~strcmp(canon, 'SolverLN')
                drop = [drop, {'method'}];
            end
            names = setdiff(names, drop, 'stable');
        end

        function [modName, clsName] = nativeOptionsClass(canon)
            % NATIVEOPTIONSCLASS  Canonical solver name -> native options class.
            modName = '';
            clsName = '';
            switch canon
                case 'SolverMVA'
                    modName = 'line_solver.solvers.solver_mva'; clsName = 'SolverMVAOptions';
                case 'SolverBA'
                    % Native SolverBA subclasses SolverMVA, so it takes the MVA
                    % options; 'level' rides on the method name, not on kwargs.
                    modName = 'line_solver.solvers.solver_mva'; clsName = 'SolverMVAOptions';
                case 'SolverNC'
                    modName = 'line_solver'; clsName = 'SolverNCOptions';
                case 'SolverCTMC'
                    modName = 'line_solver'; clsName = 'SolverCTMCOptions';
                case 'SolverMAM'
                    modName = 'line_solver'; clsName = 'SolverMAMOptions';
                case 'SolverAG'
                    % The agent-based solver's options are its own class: they
                    % carry maxStates and the execution backend, which the
                    % generic container has no field for.
                    modName = 'line_solver.solvers.solver_ag'; clsName = 'SolverAGOptions';
                case {'SolverFluid','SolverFLD'}
                    modName = 'line_solver'; clsName = 'SolverFLDOptions';
                case 'SolverSSA'
                    modName = 'line_solver'; clsName = 'SolverSSAOptions';
                case 'SolverJMT'
                    modName = 'line_solver'; clsName = 'SolverJMTOptions';
                case 'SolverLN'
                    modName = 'line_solver'; clsName = 'SolverLNOptions';
                case 'SolverAUTO'
                    % SolverAUTOOptions carries the selection knobs only; the
                    % chosen solver's own options come from the model it picks.
                    modName = 'line_solver'; clsName = 'SolverAUTOOptions';
            end
        end

        %% ---- Solver constructors ----

        function pysolver = Solver(name, pynet, options, L)
            % SOLVER  Dispatch to the native Python solver constructor by name.
            method = 'default';
            if isfield(options, 'method') && ~isempty(options.method)
                method = char(options.method);
            end
            name = PYLINE.canonicalSolverName(name);
            pyopts = PYLINE.parseSolverOptions(options, name);
            switch name
                case 'SolverMVA'
                    pysolver = L.SolverMVA(pynet, method, pyopts);
                case 'SolverNC'
                    pysolver = L.SolverNC(pynet, method, pyopts);
                case 'SolverCTMC'
                    pysolver = L.SolverCTMC(pynet, method, pyopts);
                case 'SolverMAM'
                    pysolver = L.SolverMAM(pynet, method, pyopts);
                case 'SolverAG'
                    % The agent-based (RCAT) solver. nativeOptionsClass already
                    % named its SolverAGOptions class, so the options crossed;
                    % without this case the dispatch fell through to the
                    % catch-all and every AG solve under lang='python' died with
                    % "does not support SolverAG yet" -- which is not one of the
                    % harness's refusal phrases, so the five ag_* [M2P] parity
                    % rows failed rather than reporting a named gap.
                    pysolver = L.SolverAG(pynet, method, pyopts);
                case {'SolverFluid', 'SolverFLD'}
                    pysolver = L.SolverFluid(pynet, method, pyopts);
                case 'SolverSSA'
                    pysolver = L.SolverSSA(pynet, method, pyopts);
                case {'SolverAUTO', 'SolverAuto'}
                    pysolver = L.SolverAUTO(pynet, method, pyopts);
                case 'SolverBA'
                    pysolver = L.SolverBA(pynet, method, pyopts);
                case 'SolverJMT'
                    % Native SolverJMT reads 'default' as MATLAB does (JSIM, or the
                    % transient ensemble on a finite timespan), so the name crosses unmapped.
                    pysolver = L.SolverJMT(pynet, method, pyopts);
                otherwise
                    line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support %s yet.', name));
            end
        end

        function tf = loggerFlag(v)
            % TF = LOGGERFLAG(V)
            % One Logger column flag as a scalar logical. MATLAB stores it as
            % the char 'true'/'false' and the native node wants a bool; a
            % logical() cast on the char is BOTH the wrong type and the wrong
            % value, since every character is nonzero.
            if ischar(v) || isstring(v)
                tf = strcmpi(strtrim(char(v)), 'true');
            else
                tf = logical(v(1));
            end
        end

        function name = lnLayerSolverName(solver)
            % NAME = LNLAYERSOLVERNAME(SOLVER)
            % Class of the layer solver a MATLAB SolverLN was built with, or ''
            % when it kept the default. Under lang='python' no layer is
            % constructed, so the factory is probed on a throwaway network
            % rather than read off self.solvers -- the same resolution
            % CPPLINE.lnLayerSolver performs for --layer-solver. The layer
            % solver is what the fixed point is a fixed point OF, so leaving it
            % unnamed hands the native side a different question to answer.
            % CANONICALIZE: class(MVA(model)) is 'MVA', not 'SolverMVA', because
            % the short solver classes SUBCLASS the canonical ones. Both spellings
            % happen to resolve today (line_solver exports the short aliases too),
            % so this is fragility rather than a live fault -- but every other
            % consumer of a solver name on this bridge goes through
            % canonicalSolverName, and one that does not is the shape that made
            % PYLINE.Solver refuse a valid FLD as "not supported yet".
            name = '';
            if ~isempty(solver.solvers) && ~isempty(solver.solvers{1})
                name = PYLINE.canonicalSolverName(class(solver.solvers{1}));
                return
            end
            if isprop(solver, 'solverFactory') && ~isempty(solver.solverFactory) && ...
                    isa(solver.solverFactory, 'function_handle')
                name = PYLINE.canonicalSolverName(class(solver.solverFactory(CPPLINE.probeNetwork())));
            end
        end

        function pysolver = SolverLN(pynet, options, L, layerSolverName)
            % SOLVERLN  Native SolverLN over an LQN model.
            %
            % LAYERSOLVERNAME is the MATLAB class of the LAYER solvers the
            % caller built (SolverLN holds one instance per layer). Without it
            % the native side falls back to its own default layer solver, so
            % LN(model, @(l)NC(l,...)) under lang='python' silently answered
            % with AMVA layers: on lqn_twotasks that is E1 RespT 390.1 against
            % the exact 390. The native constructor takes the factory as its
            % second positional argument, the same shape as MATLAB's.
            opts = PYLINE.parseSolverOptions(options, 'SolverLN');
            if nargin < 4 || isempty(layerSolverName)
                pysolver = L.SolverLN(pynet, opts);
                return
            end
            facsrc = sprintf('lambda m: getattr(__import__("line_solver"), "%s")(m)', char(layerSolverName));
            pysolver = L.SolverLN(pynet, py.eval(facsrc, py.dict()), opts);
        end

        %% ---- Refusals ----

        function pyUnsupported(solverName, method, reason)
            % PYUNSUPPORTED(SOLVERNAME, METHOD, REASON)
            % Refuse a getter this bridge cannot serve, naming the getter and
            % the reason, exactly as CPPLINE.cppUnsupported does for lang='cpp'.
            % A getter that is not bridged must say so: the delegation in
            % runAnalyzerPreamble sets the AVERAGE results only, so a transient
            % getter that fell through found no self.result.Tran and died on a
            % dot-index rather than on a statement about the port.
            name = char(solverName);
            if strncmpi(name, 'Solver', 6)
                name = name(7:end);
            end
            line_error('LINE:unsupported:Backend', 'PYLINE', sprintf(['lang=''python'' cannot serve Solver%s.%s: %s. ' ...
                'Use lang=''matlab'' or lang=''java'' for it.'], name, method, reason));
        end

        %% ---- Environment checks ----

        function assertPythonReady()
            % ASSERTPYTHONREADY  Verify the native line_solver is importable and
            % pin the embedded interpreter's BLAS/OpenMP thread pools to a single
            % thread. Running numpy/scipy in-process (py.*) alongside MATLAB's own
            % worker threads otherwise causes BLAS oversubscription that spins or
            % deadlocks the session on heavy linear-algebra algorithms (e.g. CTMC).
            persistent ready tpHandle %#ok<PUSE>
            if ~isempty(ready) && ready
                return
            end
            % Set before the first py.* call, so the interpreter the probe in
            % bindSupportedInterpreter loads picks single-threaded BLAS from the
            % start rather than being clamped after numpy is already up.
            setenv('OMP_NUM_THREADS', '1');
            setenv('OPENBLAS_NUM_THREADS', '1');
            setenv('MKL_NUM_THREADS', '1');
            setenv('NUMEXPR_NUM_THREADS', '1');
            PYLINE.bindSupportedInterpreter();
            % THE BRIDGE BINDS TO THIS CHECKOUT'S python/, NOT TO WHATEVER
            % line_solver THE EMBEDDED INTERPRETER HAPPENS TO CARRY. Nothing in
            % the repository configured the embedded sys.path, so the import
            % resolved against the interpreter's site-packages and had two
            % failure modes, both of which the [M2P] parity row hit:
            %   * NO line_solver AT ALL -- a bare ModuleNotFoundError, i.e. the
            %     bridge is simply unusable on that host;
            %   * A FOREIGN line_solver SHADOWING THE TREE -- e.g. the retired
            %     JPype wrapper distribution (line-solver-wrapper) left in
            %     ~/.local/lib/python3.x/site-packages. That one imports, so the
            %     row RUNS, and answers from a different engine and a different
            %     vintage than the PYTHON row it is supposed to mirror.
            % The python-hosted parity rows never had either problem because
            % their runner puts line-dev.git/python on PYTHONPATH; the MATLAB
            % rows get no such environment, so the path is asserted here instead.
            pytree = fullfile(fileparts(lineRootFolder()), 'python');
            if exist(fullfile(pytree, 'line_solver'), 'dir') == 7
                syspath = py.sys.path();
                if ~any(cellfun(@(q) strcmp(char(q), pytree), cell(syspath)))
                    syspath.insert(int32(0), pytree);
                end
            end
            try
                mod = py.importlib.import_module('line_solver');
            catch ME
                line_error('LINE:external:Python', 'PYLINE', sprintf('lang=python could not import the native line_solver package via pyenv (%s). Set pyenv to a CPython where python/ is on sys.path.', ME.message));
            end
            % IMPORTED IS NOT THE SAME AS IMPORTED FROM HERE. A line_solver
            % already resident in the interpreter (imported before this call, or
            % pinned by a .pth) keeps its own origin no matter what is prepended
            % to sys.path, and a bridge answering from a foreign package is a
            % silent wrong answer rather than a missing one -- so say which file
            % was loaded and stop.
            if exist(fullfile(pytree, 'line_solver'), 'dir') == 7
                origin = '';
                try
                    % py.getattr rather than dot access: MATLAB's dot syntax
                    % does not reach a dunder attribute on a py.module.
                    origin = char(py.getattr(mod, '__file__'));
                end
                if ~isempty(origin) && ~strncmp(origin, pytree, numel(pytree))
                    line_error('LINE:external:Python', 'PYLINE', sprintf(['lang=python imported line_solver from %s, not from ' ...
                        'this checkout''s %s. A foreign line_solver (e.g. the retired JPype ' ...
                        'line-solver-wrapper distribution) is shadowing the native package; remove it ' ...
                        'from the pyenv interpreter''s site-packages, or point pyenv at an ' ...
                        'interpreter that does not carry it.'], origin, fullfile(pytree, 'line_solver')));
                end
            end
            % MATLAB'S DOT ACCESS ON A py.module READS THE MODULE __dict__, NOT
            % getattr: a name served lazily by the PEP 562 __getattr__ of
            % line_solver/__init__.py (_LAZY_TOPLEVEL_EXPORTS: load_model, the
            % Solver* classes) fails as "Unrecognized method, property, or field
            % for class 'py.module'", and a module-level __dir__ does not help
            % (measured 2026-10-17, R2026a). py.getattr resolves it and the lazy
            % hook caches it into globals(), after which a py.module wrapper
            % obtained LATER sees it by dot (one obtained before does not). So the
            % exports the bridge reads by dot, those of '.solvers' and
            % '.io.linemodel_io', are resolved here once, before any call site
            % imports the module; everything else stays lazy.
            lazy = py.getattr(mod, '_LAZY_TOPLEVEL_EXPORTS');
            lazyNames = cell(py.list(lazy.keys()));
            for li = 1:numel(lazyNames)
                if any(strcmp(char(lazy.get(lazyNames{li})), {'.solvers', '.io.linemodel_io'}))
                    py.getattr(mod, lazyNames{li});
                end
            end
            % Runtime fallback: if numpy was already loaded with multithreaded
            % BLAS in this session, clamp the live thread pools too. The handle
            % is kept persistent so the limit is not reverted on GC.
            try
                tp = py.importlib.import_module('threadpoolctl');
                tpHandle = tp.threadpool_limits(pyargs('limits', int32(1)));
            catch
                % threadpoolctl unavailable; the env vars above cover fresh
                % interpreters. On an already-loaded multithreaded numpy without
                % threadpoolctl, restart MATLAB after setting the env vars.
            end
            ready = true;
        end

        function bindSupportedInterpreter()
            % BINDSUPPORTEDINTERPRETER  Ensure pyenv names a CPython that this
            % MATLAB release can actually load, and bind one that it can when it
            % does not.
            %
            % TWO THINGS WENT WRONG HERE AND EITHER ALONE IS ENOUGH TO LOSE THE
            % DIAGNOSIS. First, with nothing configured MATLAB auto-discovers
            % `python3` from PATH, and that is routinely NEWER than the release
            % supports -- every host of this cluster answers `python3 -V` with
            % 3.14 while R2026a loads at most 3.13, so the bridge had no usable
            % interpreter at all. Second, the guard meant to say so was DEAD
            % CODE: `pyenv` returns Executable as a STRING SCALAR, and
            % isempty("") is false for a 1x1 string, so `isempty(pe.Executable)`
            % never fired however unconfigured the environment was. Hence the
            % clear message was never reached and the first py.* call died with
            % MATLAB's own "Python commands require a supported version of
            % CPython" -- an error naming neither the interpreter nor the bridge,
            % which reached the [M2P] parity rows as "solver missing from
            % output". Emptiness is therefore tested on char(), never on the
            % string property.
            %
            % So the interpreter is asserted the way sys.path is asserted in
            % assertPythonReady: probe it, and when it cannot serve, bind one
            % that can. LINE_PYTHON pins an executable and is tried first.
            % pyenv PERSISTS its choice across MATLAB sessions, so a switch is
            % announced rather than made silently.
            if PYLINE.interpreterUsable()
                return
            end
            pe = pyenv;
            defaultExe = char(pe.Executable);
            if isempty(defaultExe)
                defaultExe = '<unset>';
            end
            % An interpreter already loaded into this MATLAB cannot be swapped:
            % pyenv('Version',...) errors while Status is Loaded/OutOfProcess.
            if ~strcmp(pe.Status, 'NotLoaded')
                line_error('LINE:external:Python', 'PYLINE', sprintf(['lang=python: the loaded Python (%s, version %s) cannot run ' ...
                    'py.* commands, and MATLAB cannot replace an interpreter once it is loaded. Restart ' ...
                    'MATLAB and set pyenv(''Version'', <supported CPython>), or set LINE_PYTHON, before solving.'], ...
                    defaultExe, char(pe.Version)));
            end
            tried = {};
            cands = PYLINE.candidateInterpreters();
            for k = 1:numel(cands)
                exe = cands{k};
                tried{end+1} = exe; %#ok<AGROW>
                try
                    pyenv('Version', exe);
                catch
                    continue % this MATLAB refuses that version outright
                end
                if PYLINE.interpreterUsable()
                    line_warning('PYLINE', sprintf(['lang=python: the pyenv default (%s) is not a CPython ' ...
                        'this MATLAB release can load; bound %s instead. pyenv persists this choice; set ' ...
                        'LINE_PYTHON to pin a different interpreter.'], defaultExe, exe));
                    return
                end
            end
            if isempty(tried)
                triedMsg = 'no candidate interpreter was found on PATH';
            else
                triedMsg = sprintf('tried: %s', strjoin(tried, ', '));
            end
            line_error('LINE:external:Python', 'PYLINE', sprintf(['lang=python requires a MATLAB Python environment this release ' ...
                'can load; the pyenv default (%s) cannot run py.* commands and no alternative worked (%s). ' ...
                'Install a supported CPython, or set LINE_PYTHON / pyenv(''Version'',...) to one.'], ...
                defaultExe, triedMsg));
        end

        function tf = interpreterUsable()
            % INTERPRETERUSABLE  True when py.* commands actually execute.
            % Loading is the only reliable test: pyenv reports the CONFIGURED
            % executable, not whether MATLAB can bind it.
            %
            % THE PROBE MUST BE A PLAIN FUNCTION CALL, and `py.sys.version_info`
            % is not one. `sys.version_info` is a structseq TYPE, so MATLAB is
            % free to read `py.sys.version_info` as a CONSTRUCTOR and call it,
            % which raises `TypeError: cannot create 'sys.version_info'
            % instances` against a perfectly healthy interpreter. Which reading
            % MATLAB takes is not stable across a session: measured 2026-09-08,
            % every probe below answered before `dispatch_closed` ran and only
            % this one failed after it, with `py.str`, `py.list` and
            % `importlib.import_module` all still fine.
            %
            % The cost of getting it wrong is the whole rest of the session:
            % bindSupportedInterpreter reports "cannot run py.* commands", and
            % MATLAB cannot swap a loaded interpreter, so every later row sees
            % the same refusal. That is what skipped all 174 [M2P] parity rows
            % of run 20260908_104240 from `dispatch_closed` onwards, against an
            % interpreter that was answering the whole time.
            tf = false;
            pe = pyenv;
            if isempty(char(pe.Executable))
                return
            end
            try
                rlim = py.sys.getrecursionlimit(); %#ok<NASGU> the call itself forces the load
                tf = true;
            catch
                tf = false;
            end
        end

        function exes = candidateInterpreters()
            % CANDIDATEINTERPRETERS  Executables to try, newest first, when the
            % pyenv default cannot serve. No MATLAB-release-to-CPython table is
            % kept: a version this release refuses simply fails its probe in
            % bindSupportedInterpreter and the next candidate is tried, so the
            % list stays correct as both sides move.
            exes = {};
            pinned = getenv('LINE_PYTHON');
            if ~isempty(pinned)
                exes{end+1} = pinned;
            end
            names = {'python3.13','python3.12','python3.11','python3.10','python3.9'};
            if ispc
                lookup = 'where ';
            else
                lookup = 'command -v ';
            end
            for i = 1:numel(names)
                [rc, out] = system([lookup names{i}]);
                out = strtrim(out);
                if rc == 0 && ~isempty(out)
                    % `where` can return several matches, one per line.
                    lines = strsplit(out, newline);
                    exes{end+1} = strtrim(lines{1}); %#ok<AGROW>
                end
            end
            exes = unique(exes, 'stable');
        end

    end
end
