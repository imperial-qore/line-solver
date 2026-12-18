classdef Options
    % Solver options to line-cli flags. Part of the CPPLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function args = optionFlags(options, token, solverName)
            % ARGS = OPTIONFLAGS(OPTIONS, TOKEN, SOLVERNAME)
            % The subset of SolverOptions line-cli honours for METHOD NAME, forwarded
            % only where the caller overrode the MATLAB default.
            args = {};
            if isempty(options) || ~isstruct(options)
                return
            end
            % --arith is the one flag with no lang='java' counterpart: it is
            % what the C++ port exists for. Absent, the port runs in double,
            % which is the only setting comparable with the other backends.
            if isfield(options, 'arith') && ~isempty(options.arith) && ...
                    ~strcmpi(char(options.arith), 'double')
                args = [args, {'--arith', char(options.arith)}];
            end
            % NOTHING IS RESOLVED HERE FOR THE FLUID SOLVER: line-cli resolves
            % 'default' itself (fluid_resolve_default_method), and forwarding a
            % name computed on this side would override that resolution with one
            % taken from a different model struct.
            if isfield(options, 'method') && ~isempty(options.method) && ...
                    ~strcmp(char(options.method), 'default')
                args = [args, {'--method', char(options.method)}];
            end
            % ba/ssa/ctmc/jmt have no convergence loop to control and line-cli refuses these flags on them; mam carries tol and iter_max but not iter_tol.
            if ~any(strcmp(token, {'ba', 'ssa', 'ctmc', 'jmt'}))
                tol = CPPLINE.overridden(options, 'tol', 1e-4);
                if ~isempty(tol)
                    args = [args, {'--tol', CPPLINE.num2arg(tol)}];
                end
                iterMax = CPPLINE.overridden(options, 'iter_max', 1000);
                if ~isempty(iterMax) && iterMax > 0
                    args = [args, {'--iter_max', sprintf('%d', round(iterMax))}];
                end
                if ~any(strcmp(token, {'mam', 'ag'}))
                    iterTol = CPPLINE.overridden(options, 'iter_tol', 1e-4);
                    if ~isempty(iterTol)
                        args = [args, {'--iter_tol', CPPLINE.num2arg(iterTol)}];
                    end
                end
            end
            % SolverAG's own knob. maxStates is a TRUNCATION LEVEL and therefore
            % part of the answer rather than a budget, so it travels: a run
            % truncated at the port's 100 when the caller asked for 500 is a
            % different number reported as theirs. The execution backend
            % travels too: exec and nworkers cross by their schema cpp flags
            % (--exec, --nworkers) in configFlags below, while endpoints is
            % translated here because line-cli reads it as ONE comma-separated
            % list, which the generic jsonencode of a cell array would not be.
            if strcmp(token, 'ag') && isfield(options, 'config') && isstruct(options.config)
                maxStates = [];
                if isfield(options.config, 'maxStates')
                    maxStates = CPPLINE.overridden(options.config, 'maxStates', 100);
                end
                if ~isempty(maxStates) && maxStates > 0
                    args = [args, {'--max-states', sprintf('%d', round(maxStates))}];
                end
                if isfield(options.config, 'endpoints') && ~isempty(options.config.endpoints)
                    ep = options.config.endpoints;
                    if ischar(ep) || isstring(ep)
                        ep = cellstr(ep);
                    end
                    args = [args, {'--endpoints', strjoin(cellfun(@char, ep, 'UniformOutput', false), ',')}];
                end
            end
            % A sample path has a length and a stream; JSIM has both, and dropping them would run at the port's defaults rather than the caller's seed.
            if any(strcmp(token, {'ssa', 'jmt'}))
                if isfield(options, 'samples') && ~isempty(options.samples) && options.samples > 0
                    args = [args, {'--samples', sprintf('%d', round(options.samples))}];
                end
                % options.seed defaults to a positive value in MATLAB, and
                % line-cli refuses 0 outright, so only a positive one is sent.
                if isfield(options, 'seed') && ~isempty(options.seed) && options.seed > 0
                    args = [args, {'--seed', sprintf('%d', round(options.seed))}];
                end
                % options.confint (true = 95%, or a level in (0,1)): batch-means half-widths
                if strcmp(token, 'ssa') && isfield(options, 'confint') && ~isempty(options.confint)
                    [ciOn, ciLevel] = Solver.parseConfInt(options.confint);
                    if ciOn
                        args = [args, {'--confint', CPPLINE.num2arg(ciLevel)}];
                    end
                end
                % the fixed step of SSA 'tstep' (line-cli takes --timestep there)
                if strcmp(token, 'ssa') && isfield(options, 'method') && strcmpi(char(options.method), 'tstep') && ...
                        isfield(options, 'timestep') && ~isempty(options.timestep) && options.timestep > 0
                    args = [args, {'--timestep', CPPLINE.num2arg(options.timestep)}];
                end
            end
            % The cutoff bounds an open population inside a state space; it is a
            % SolverCTMC option and reaches every CTMC analysis.
            if strcmp(token, 'ctmc')
                if isfield(options, 'cutoff') && ~isempty(options.cutoff)
                    c = max(options.cutoff(:));
                    if isfinite(c) && c > 0
                        args = [args, {'--cutoff', CPPLINE.num2arg(c)}];
                    end
                end
            end
            % The QRF reduction bounds of SolverBA read their blocking tables
            % and their load-dependent scaling from options.config; without
            % them the port refuses qrf.bas and qrf.rsrd outright, exactly as
            % sn_to_qrf_params does here.
            if strcmp(token, 'ba')
                lvl = CPPLINE.overridden(options, 'level', 2);
                if ~isempty(lvl) && lvl > 0
                    args = [args, {'--level', sprintf('%d', round(lvl))}];
                end
                if isfield(options, 'config') && isstruct(options.config)
                    if isfield(options.config, 'qrf_params') && ~isempty(options.config.qrf_params)
                        args = [args, {'--qrf-params', CPPLINE.qrfParamsJson(options.config.qrf_params)}];
                    end
                    if isfield(options.config, 'qrf_alpha') && ~isempty(options.config.qrf_alpha)
                        args = [args, {'--qrf-alpha', jsonencode(CPPLINE.rowCells(options.config.qrf_alpha))}];
                    end
                end
            end
            % AMVA multiserver rule: a rule that does not reach the solver
            % leaves it answering under 'default' while the caller believes
            % their own choice was applied. jmt simulates the multiserver directly and line-cli refuses the flag on it.
            if ~strcmp(token, 'jmt') && isfield(options, 'config') && isstruct(options.config) && ...
                    isfield(options.config, 'multiserver') && ...
                    ~isempty(options.config.multiserver) && ...
                    ~strcmp(char(options.config.multiserver), 'default')
                args = [args, {'--multiserver', char(options.config.multiserver)}];
            end
            % Every other config key crosses by its schema cpp flag. replications travels only
            % on the JMT transient (jmtReplicationFlags) and passage_method only with -a firstpasst.
            args = [args, CPPLINE.configFlags(options, solverName, {'multiserver', 'maxStates', 'endpoints', ...
                'qrf_params', 'qrf_alpha', 'replications', 'passage_method', 'nreplicas'})];
        end

        function args = configFlags(options, solverName, handled)
            % ARGS = CONFIGFLAGS(OPTIONS, SOLVERNAME, HANDLED)
            % The line-cli flag of every options.config key whose value differs
            % from the MATLAB default of SOLVERNAME, read off the schema cpp
            % column (lineConfigSchema). HANDLED names keys the caller translates
            % itself. A key with no flag never reaches here at a non-default value
            % (lineConfigValidate refuses it), and a value its flag cannot state
            % (a switch asked for the other way) is refused rather than dropped.
            % Internal keys are LINE plumbing that line-cli recomputes.
            args = {};
            if ~isstruct(options) || ~isfield(options, 'config') || ~isstruct(options.config)
                return
            end
            schema = lineConfigSchema();
            cfg = options.config;
            keys = fieldnames(cfg);
            defCfg = [];
            for i = 1:numel(keys)
                nm = keys{i};
                if any(strcmp(nm, handled)) || ~isKey(schema, nm) || schema(nm).internal
                    continue
                end
                [placed, places] = lineConfigPlaced(schema(nm).cpp);
                v = cfg.(nm);
                if ~placed || isempty(v)
                    continue
                end
                [d, ~, defCfg] = lineConfigDefault(nm, solverName, defCfg);
                if isequal(v, d)
                    continue
                end
                flag = places{1};
                if islogical(d) || islogical(v)
                    on = logical(v);
                    if strncmp(flag, '--no-', 5) ~= on
                        args = [args, {flag}]; %#ok<AGROW>
                    else
                        line_error('LINE:unsupported:ConfigKey', 'CPPLINE', ['options.config.%s=%d ' ...
                            'cannot be stated to line-cli, whose switch %s only sets the other value. ' ...
                            'Use lang=''matlab''.'], nm, on, flag);
                    end
                elseif ischar(v) || isstring(v)
                    args = [args, {flag, char(v)}]; %#ok<AGROW>
                elseif isnumeric(v) && isscalar(v)
                    args = [args, {flag, CPPLINE.num2arg(v)}]; %#ok<AGROW>
                elseif isstruct(v) || iscell(v) || isnumeric(v)
                    args = [args, {flag, jsonencode(v)}]; %#ok<AGROW>
                else
                    line_error('LINE:unsupported:ConfigKey', 'CPPLINE', ['options.config.%s holds a ' ...
                        '%s, which has no line-cli form. Use lang=''matlab''.'], nm, class(v));
                end
            end
        end

        function c = rowCells(A)
            % C = ROWCELLS(A)
            % A numeric matrix as a cell of its rows, so that jsonencode always
            % emits an array of arrays. A bare one-row matrix encodes FLAT,
            % which the CLI reads as a vector and not as a one-row table.
            A = double(A);
            c = cell(size(A, 1), 1);
            for i = 1:size(A, 1)
                c{i} = A(i, :);
            end
        end

        function txt = qrfParamsJson(qp)
            % TXT = QRFPARAMSJSON(QP)
            % options.config.qrf_params as the --qrf-params document. ZM is not
            % sent: the CLI derives it from ZZ, as every codebase now does.
            if ~isstruct(qp)
                line_error('LINE:input:Option', 'CPPLINE', 'options.config.qrf_params must be a struct.');
            end
            required = {'f', 'MR', 'BB', 'MM', 'MM1', 'ZZ'};
            for i = 1:numel(required)
                if ~isfield(qp, required{i})
                    line_error('LINE:input:Option', 'CPPLINE', sprintf(['options.config.qrf_params must contain ' ...
                        'field ''%s'' for the QRF blocking bounds.'], required{i}));
                end
            end
            doc = struct();
            doc.f = double(qp.f);
            doc.MR = double(qp.MR);
            doc.BB = CPPLINE.rowCells(qp.BB);
            doc.MM = CPPLINE.rowCells(qp.MM);
            doc.MM1 = CPPLINE.rowCells(qp.MM1);
            doc.ZZ = double(qp.ZZ(:)');
            if isfield(qp, 'F') && ~isempty(qp.F)
                doc.F = double(qp.F(:)');
            end
            txt = jsonencode(doc);
        end

        function flags = jmtReplicationFlags(solverName, options)
            % FLAGS = JMTREPLICATIONFLAGS(SOLVERNAME, OPTIONS)
            % --jmt-replications for a SolverJMT transient (-a tran, -a tranprob), from
            % options.config.replications or its flat alias options.replications.
            %
            % ONLY FOR METHOD 'default', which is the ensemble: an explicit 'jsim' is one
            % JSIM run and line-cli refuses a count beside it rather than dropping it.
            flags = {};
            if ~strcmp(CPPLINE.solverToken(solverName), 'jmt') || ~isstruct(options)
                return
            end
            if isfield(options, 'method') && ~isempty(options.method) && ...
                    ~strcmp(char(options.method), 'default')
                return
            end
            R = [];
            if isfield(options, 'config') && isstruct(options.config) && ...
                    isfield(options.config, 'replications') && ~isempty(options.config.replications)
                R = options.config.replications;
            elseif isfield(options, 'replications') && ~isempty(options.replications)
                R = options.replications;
            end
            if isempty(R)
                return
            end
            if ~isnumeric(R) || ~isscalar(R) || ~isfinite(R) || R < 1 || R ~= round(R)
                line_error('LINE:input:Option', 'CPPLINE', 'options.config.replications must be an integer >= 1.');
            end
            flags = {'--jmt-replications', sprintf('%d', round(R))};
        end

        function v = overridden(options, field, defaultValue)
            % V = OVERRIDDEN(OPTIONS, FIELD, DEFAULTVALUE)
            % The option value when the caller moved it off the MATLAB default,
            % [] otherwise.
            v = [];
            if ~isfield(options, field) || isempty(options.(field))
                return
            end
            val = options.(field);
            if ~isnumeric(val) || ~isscalar(val) || ~isfinite(val)
                return
            end
            if abs(val - defaultValue) <= 1e-15 * max(1, abs(defaultValue))
                return
            end
            v = val;
        end

        function s = num2arg(x)
            % S = NUM2ARG(X)  Round-trip-exact decimal form of a scalar knob.
            s = sprintf('%.17g', double(x));
        end

        function flags = stateFlags(nodeIndex, state)
            % FLAGS = STATEFLAGS(NODEINDEX, STATE)
            % `getProb(node, state)`'s second argument as argv: the node it
            % belongs to and its ENCODED ROW, comma separated. Empty when no
            % state was passed, which leaves the model's declared one standing.
            flags = {};
            if isempty(state)
                return
            end
            flags = {'--node', sprintf('%d', round(nodeIndex)), '--state', ...
                strjoin(arrayfun(@(v) sprintf('%d', round(v)), state(:)', ...
                'UniformOutput', false), ',')};
        end

        function spec = passageSetSpec(S)
            % SPEC = PASSAGESETSPEC(S)
            % A state set as the --passage-from/--passage-into wire syntax:
            % rows joined by ';', entries by ','. STATE ROWS travel rather than
            % row indices, because the two enumerations need not order (or even
            % purge) states identically -- line-cli resolves rows by content
            % against the space its own engine enumerated.
            rows = cell(1, size(S,1));
            for i = 1:size(S,1)
                rows{i} = strjoin(arrayfun(@(v) sprintf('%.17g', v), S(i,:), ...
                    'UniformOutput', false), ',');
            end
            spec = strjoin(rows, ';');
        end

        function options = pnormMethod(options)
            % OPTIONS = PNORMMETHOD(OPTIONS)
            % Restate MATLAB's p-norm smoothing request in line-cli's own terms.
            %
            % THE TWO SIDES SELECT THE SMOOTHING DIFFERENTLY, and only the
            % symbolic getters notice, because a min-scaled drift has no
            % Jacobian and so must be smoothed before it can be differentiated
            % at all. MATLAB turns the smoothing on whenever options.config.pstar
            % is set, leaving the METHOD name alone (solver_fluid_symodes,
            % use_pnorm); line-cli turns it on only under --method pnorm and has
            % no flag carrying the exponent, so it always smooths at its own
            % p = 20. Forwarding 'matrix' would therefore have line-cli refuse a
            % model MATLAB answers for, under a message about a kink the caller
            % had already smoothed away.
            %
            % A DIFFERENT EXPONENT IS REFUSED RATHER THAN ROUNDED TO 20: p sets
            % how sharply the smoothed min approaches the kink, so answering at
            % another p is answering about another drift.
            if isempty(options) || ~isstruct(options)
                return
            end
            pstar = [];
            if isfield(options, 'pstar') && ~isempty(options.pstar)
                pstar = options.pstar;
            elseif isfield(options, 'config') && isstruct(options.config) && ...
                    isfield(options.config, 'pstar') && ~isempty(options.config.pstar)
                pstar = options.config.pstar;
            end
            if isempty(pstar)
                return
            end
            p = unique(double(pstar(:)));
            if ~isscalar(p) || p ~= CPPLINE.CLI_PSTAR
                line_error('LINE:unsupported:Backend', 'CPPLINE', sprintf(['lang=''cpp'' cannot serve the symbolic ' ...
                    'getters at this smoothing: line-cli selects the p-norm smoothing with ' ...
                    '--method pnorm and carries no flag for its exponent, so it can only ' ...
                    'answer at p = %g, while options.config.pstar asks for %s. Use p = %g, ' ...
                    'or solve with lang=''matlab''.'], CPPLINE.CLI_PSTAR, ...
                    mat2str(p(:)'), CPPLINE.CLI_PSTAR));
            end
            options.method = 'pnorm';
        end

        function args = lnKnobs(options)
            % ARGS = LNKNOBS(OPTIONS)
            % Translate the SolverLN options into layered-path CLI flags,
            % refusing every setting the flag set cannot carry. A knob with no
            % CLI counterpart is an error and not a silent drop: relax and
            % relax_factor change the fixed point the MATLAB solver converges
            % to. layering has no flag either, but folds into --method exactly.
            args = {};
            if isempty(options) || ~isstruct(options)
                return
            end
            % --METHOD ON THE LAYERED PATH NAMES THE LN METHOD, and line-cli
            % takes every name SolverLN.listValidMethods lists plus the aliases
            % lqn_ln_method folds (`line_cli.cpp`, the layered knob check). It did not
            % always: `2d30384bc3 c feat: add SolverLN moment3, transient, sens,
            % bounds` (2026-07-31) added them and touched no matlab/ file, so
            % this bridge went on refusing "the layered path takes no --method"
            % for six weeks after it did. A refusal is a CLAIM ABOUT THE PORT and
            % goes stale exactly like a feature list; lqn_moment3[M2C] was skipped
            % as an unsupported limit while line-cli could serve it.
            %
            % The srvn* and flat* names choose the LAYERING and the ENCODING,
            % and C++ SolverLN::build_layers resolves them exactly as
            % buildLayers.m does, so they are forwarded too. line-cli has no
            % config.layering: a 'flat' layering is folded into the method here,
            % as buildLayers.m folds it (srvn/srvn.cs/default become flat.cs,
            % srvn.ph is refused there with the reference's sentence).
            %
            % The per-analysis rule (mw.* is an -a avg answer only) is NOT
            % copied here: line-cli enforces it and refuses by name through its
            % exit-2 channel, which analysisViaCpp relays. One copy of a rule is
            % what keeps this from drifting again.
            lnMethod = 'default';
            if isfield(options, 'method') && ~isempty(options.method)
                lnMethod = lower(char(options.method));
            end
            layering = 'srvn';
            if isfield(options, 'config') && isstruct(options.config) && ...
                    isfield(options.config, 'layering') && ~isempty(options.config.layering)
                layering = lower(char(options.config.layering));
            end
            if ~any(strcmp(layering, {'srvn', 'flat', 'squashed'}))
                line_error('LINE:input:Option', 'CPPLINE', sprintf('Unknown layering strategy ''%s'', use ''srvn'' or ''flat''.', layering));
            end
            if ~strcmp(layering, 'srvn') && ~any(strcmp(lnMethod, {'mw.upper', 'mw.lower'}))
                % (mw.* solves no layer at all, so the layering cannot move it.)
                % buildLayers.m: a flat layering turns every srvn request into
                % flat.cs, refuses srvn.ph, and leaves the flat.* names as given.
                switch lqn_ln_method(lnMethod)
                    case {'srvn', 'srvn.cs'}
                        lnMethod = 'flat.cs';
                    case 'srvn.ph'
                        line_error('LINE:unsupported:Method', 'CPPLINE', sprintf(['method=''srvn.ph'' requires the srvn layering, ' ...
                            'because it replaces each server by a submodel of its own; got ''%s''. ' ...
                            'Use method=''srvn.cs'' for that layering.'], layering));
                    case {'flat.cs', 'flat.ph'}
                    otherwise
                        CPPLINE.cppUnsupported('SolverLN', sprintf('method=''%s'' under config.layering=''%s''', lnMethod, layering), ...
                            ['the C++ layered path squashes the servers only under the flat.cs and ' ...
                            'flat.ph methods, and has no flat variant of this one']);
                end
            end
            if ~strcmp(lnMethod, 'default')
                if any(strcmp(lnMethod, {'moment3', 'mw.upper', 'mw.lower', 'srvn', 'srvn.ph', 'srvn.cs', ...
                        'flat', 'flat.cs', 'flat.ph', 'srvncs', 'ph', 'cs', 'flatcs', 'flatph', ...
                        'squashed', 'squashed.ph'}))
                    args = [args, {'--method', lnMethod}];
                else
                    CPPLINE.cppUnsupported('SolverLN', sprintf('method=''%s''', lnMethod), ...
                        ['--method on the layered path takes the LN methods (srvn*, flat*, ' ...
                        'moment3, mw.upper, mw.lower), and this name is none of them']);
                end
            end
            iterTol = CPPLINE.overridden(options, 'iter_tol', 5e-3);
            if ~isempty(iterTol)
                args = [args, {'--iter_tol', CPPLINE.num2arg(iterTol)}];
            end
            iterMax = CPPLINE.overridden(options, 'iter_max', 200);
            if ~isempty(iterMax) && iterMax > 0
                args = [args, {'--iter_max', sprintf('%d', round(iterMax))}];
            end
            if isfield(options, 'config') && isstruct(options.config)
                cfg = options.config;
                if isfield(cfg, 'interlocking') && ~isempty(cfg.interlocking) && ~cfg.interlocking
                    args = [args, {'--no-interlocking'}];
                end
            end
            args = [args, CPPLINE.configFlags(options, 'LN', {'interlocking', 'layering'})];
        end

    end
end
