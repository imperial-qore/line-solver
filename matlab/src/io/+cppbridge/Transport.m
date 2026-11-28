classdef Transport
    % line-cli resolution, the subprocess and its JSON transport, and the
    % bridge's refusals. Part of the CPPLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        %% ---- binary resolution and transport ----------------------------

        function binary = findLineCli()
            % BINARY = FINDLINECLI()
            % Locate the line-cli executable. Search order, most explicit
            % first: the LINE_CLI_BINARY environment variable, the checkout's
            % common/ directory, the in-tree cpp/build directories, then PATH.
            % Errors rather than returning '' so a missing binary cannot be
            % mistaken for a solver refusal further down.
            binary = '';
            envBin = getenv('LINE_CLI_BINARY');
            if ~isempty(envBin)
                if exist(envBin, 'file') == 2
                    binary = envBin;
                    return
                end
                line_error('LINE:input:Option', 'CPPLINE', sprintf(['LINE_CLI_BINARY is set to ''%s'', ' ...
                    'which is not an existing file.'], envBin));
            end

            exeName = 'line-cli';
            if ispc
                exeName = 'line-cli.exe';
            end
            root = lineRootFolder();     % .../matlab
            repo = fileparts(root);      % checkout root
            cands = {fullfile(repo, 'common', exeName), ...
                fullfile(repo, 'cpp', 'build', exeName), ...
                fullfile(repo, 'cpp', 'build-gmp', exeName)};
            for k = 1:numel(cands)
                if exist(cands{k}, 'file') == 2
                    binary = cands{k};
                    return
                end
            end

            % PATH lookup, last because it is the least attributable.
            if ispc
                [st, out] = system(['where ' exeName]);
            else
                [st, out] = system(['command -v ' exeName]);
            end
            if st == 0
                out = strtrim(strtok(out, sprintf('\n')));
                if ~isempty(out) && exist(out, 'file') == 2
                    binary = out;
                    return
                end
            end

            % Nothing local: fetch the published build for this platform, the
            % way lineStart fetches jline.jar. LINE_CLI_DOWNLOAD=0 refuses it.
            % lineDownloadLineCli errors with its own guidance when this
            % platform has no published build or the fetch fails, so a binary
            % that could have been had is never mistaken for one that could not.
            binary = lineDownloadLineCli(true);
        end

        function results = runLineCli(binary, args)
            % RESULTS = RUNLINECLI(BINARY, ARGS)
            % Run one line-cli invocation (ARGS a cellstr of argv entries after
            % the binary) and return the jsondecode'd object. This is the seam
            % an in-process binding would replace: nothing above it knows a
            % process was involved.
            % MATLAB's own libstdc++ shadows the host one on LD_LIBRARY_PATH,
            % so a binary built against this toolchain fails to load; see
            % line_native_env.
            % options.timeout: line-cli stops itself on --timeout (solveViaCpp);
            % the kill bound only reaps a process that overran it by the grace.
            killPrefix = lineTimeoutKillPrefix();
            cmd = [killPrefix line_native_env() sprintf('"%s"', binary)];
            for k = 1:numel(args)
                cmd = [cmd ' ' CPPLINE.shellQuote(args{k})]; %#ok<AGROW>
            end
            errFile = [tempname '.err'];
            cleaner = onCleanup(@() CPPLINE.tryDelete(errFile)); %#ok<NASGU>
            [status, out] = system([cmd ' 2> ' CPPLINE.shellQuote(errFile)]);
            errText = '';
            if exist(errFile, 'file') == 2
                errText = strtrim(fileread(errFile));
            end
            if lineTimeoutKilled(status, killPrefix)
                line_error('LINE:numerical:Timeout', 'CPPLINE', sprintf(['line-cli was killed on the ' ...
                    'wall-clock time budget (options.timeout) and wrote no result.\nstderr:\n%s'], errText));
            end
            if status ~= 0
                % A STALE BINARY IS THE FIRST THING TO RULE OUT: -o json on the
                % model-solving path postdates this bridge's need for it, and a
                % binary predating it refuses with this exact phrase.
                if contains(errText, 'prints only -o readable')
                    line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['''%s'' is a STALE line-cli: it predates ' ...
                        'the -o json output path this bridge needs. Rebuild it (cpp/make.sh) ' ...
                        'or point LINE_CLI_BINARY at a fresh one.'], binary));
                end
                % EXIT 2 IS LINE-CLI'S REFUSAL CHANNEL and exit 3 its failure
                % one: main() turns every line::Error (UnsupportedError,
                % InputError, ...) into "line-cli: <msg>" and exit 2, and any
                % other exception into "unexpected failure" and exit 3. Reporting
                % both as "exited with code N" told a reader -- human or harness
                % -- that the port CRASHED where it had in fact DECLINED, by
                % name. The CLI's own sentence is relayed verbatim either way,
                % because that message is the port's contract with the caller.
                % line-cli prints the failure's vocabulary id as "line-cli: [<id>] msg"
                % (a binary predating the id prints none: exit 2 is then unclassified, exit 3 external)
                cliId = line_error_foreign_id(MException('lineCli:stderr', '%s', errText));
                if status == 2
                    refusal = sprintf(['lang=''cpp'' cannot serve this model: ' ...
                        'line-cli refused it.\nline-cli: %s\nstdout:\n%s'], ...
                        errText, strtrim(out));
                    if isempty(cliId)
                        line_error('CPPLINE', refusal);
                    end
                    line_error(cliId, 'CPPLINE', refusal);
                end
                if isempty(cliId)
                    cliId = 'LINE:external:Cpp';
                end
                line_error(cliId, 'CPPLINE', sprintf('line-cli exited with code %d.\nstderr:\n%s\nstdout:\n%s', ...
                    status, errText, strtrim(out)));
            end
            if ~isempty(errText)
                line_warning('CPPLINE', 'line-cli: %s\n', errText);
            end
            results = CPPLINE.extractJsonObject(out, binary);
        end

        function obj = extractJsonObject(text, binary)
            % OBJ = EXTRACTJSONOBJECT(TEXT, BINARY)
            % Decode the first complete JSON object in TEXT, ignoring the
            % solver banner line-cli prints ahead of it.
            if nargin < 2
                binary = 'line-cli';
            end
            start = strfind(text, '{');
            if isempty(start)
                % THE SILENT STALE-BINARY SIGNATURE: -s ssa and -s fluid used to
                % accept -o json and print the readable table anyway, so an old
                % build exits 0 with a brace-free table.
                if contains(text, 'Station') && contains(text, 'JobClass')
                    line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['''%s'' answered -o json with the READABLE ' ...
                        'table, which means it predates the shared JSON emitter for the ' ...
                        '-s ssa and -s fluid arms. Rebuild it (cpp/make.sh).'], binary));
                end
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf('no JSON object found in line-cli output:\n%s', strtrim(text)));
            end
            jsonText = text(start(1):end);
            stop = CPPLINE.matchingBrace(jsonText);
            if stop > 0
                jsonText = jsonText(1:stop);
            end
            try
                obj = jsondecode(jsonText);
            catch ME
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf('could not parse line-cli JSON output: %s\n%s', ...
                    ME.message, strtrim(text)));
            end
        end

        function stop = matchingBrace(s)
            % STOP = MATCHINGBRACE(S)
            % Index of the '}' closing the '{' at S(1), scanning outside string
            % literals so a brace inside a name cannot end the object early.
            depth = 0;
            inStr = false;
            escaped = false;
            for k = 1:numel(s)
                c = s(k);
                if inStr
                    if escaped
                        escaped = false;
                    elseif c == '\'
                        escaped = true;
                    elseif c == '"'
                        inStr = false;
                    end
                    continue
                end
                switch c
                    case '"'
                        inStr = true;
                    case '{'
                        depth = depth + 1;
                    case '}'
                        depth = depth - 1;
                        if depth == 0
                            stop = k;
                            return
                        end
                end
            end
            stop = 0;
        end

        function q = shellQuote(tok)
            % Q = SHELLQUOTE(TOK)  Quote one argv entry for the platform shell.
            tok = char(tok);
            if ispc
                q = ['"' strrep(tok, '"', '""') '"'];
            else
                q = ['''' strrep(tok, '''', '''\''''') ''''];
            end
        end

        function tryDelete(f)
            % TRYDELETE  Best-effort temp-file removal.
            if exist(f, 'file') == 2
                delete(f);
            end
        end

        %% ---- solver method name and refusals ----------------------------------

        function token = solverToken(solverName)
            % TOKEN = SOLVERTOKEN(SOLVERNAME)
            % The line-cli -s method name for a LINE solver name. The C++
            % model-solving path's token set is NOT the JAR's: it has 'ag' and
            % 'ba', which the JAR CLI lacks. It does carry 'jmt', which drives
            % the same JMT.jar the MATLAB wrapper drives, and lacks the lqns,
            % lqsim and qnsolver binaries SolverLQNS wraps.
            %
            % THE TABLE IS THE AUTHORITY FOR WHAT lang='cpp' ACCEPTS, so a token
            % missing here makes a CLI arm unreachable however complete the port
            % is -- `ag` was: `line-cli -s ag` served -a avg, its four views and
            % -a cdf, and native Python's `_CPP_SOLVER_TOKENS` already carried
            % it, while this switch refused SolverAG outright and every `ag_*`
            % [M2C] parity row read as a named gap in the C++ solver.
            name = upper(char(solverName));
            if strncmp(name, 'SOLVER', 6)
                name = name(7:end);
            end
            switch name
                case 'MVA',   token = 'mva';
                case 'NC',    token = 'nc';
                case 'CTMC',  token = 'ctmc';
                case 'MAM',   token = 'mam';
                case {'FLD','FLUID'}, token = 'fluid';
                case 'SSA',   token = 'ssa';
                case 'BA',    token = 'ba';
                case 'AG',    token = 'ag';
                case 'JMT',   token = 'jmt';
                case 'AUTO',  token = 'auto';
                otherwise
                    line_error('LINE:unsupported:Backend', 'CPPLINE', sprintf(['lang=''cpp'' is not available for solver ' ...
                        '''%s'': the C++ model-solving path serves ag, auto, ba, ctmc, fluid, ' ...
                        'jmt, mam, mva, nc and ssa. LDES is a JSON subprocess client in every ' ...
                        'codebase and keeps its own path, LQNS wraps the LQNS-distribution binaries ' ...
                        'the port does not carry, and a LayeredNetwork goes through the layered ' ...
                        'path instead. Use lang=''matlab'', lang=''java'' or lang=''python''.'], solverName));
            end
        end

        function cppUnsupported(solverName, method, reason)
            % CPPUNSUPPORTED(SOLVERNAME, METHOD, REASON)
            % Refuse a getter this bridge cannot serve, naming the getter and
            % the reason. THE REASON IS THE POINT: what is unreachable is
            % unreachable for a specific, per-getter cause, and collapsing those
            % into one message would tell a caller to stop asking for something
            % the port may be one arm away from answering.
            name = char(solverName);
            if strncmpi(name, 'Solver', 6)
                name = name(7:end);
            end
            line_error('LINE:unsupported:Backend', 'CPPLINE', sprintf(['lang=''cpp'' cannot serve Solver%s.%s: %s. ' ...
                'Use lang=''matlab'', lang=''java'' or lang=''python'' for it.'], name, method, reason));
        end

        %% ---- model-solving path -----------------------------------------

        function results = solveViaCpp(solverName, model, options, analysis, flags)
            % RESULTS = SOLVEVIACPP(SOLVERNAME, MODEL, OPTIONS, ANALYSIS, FLAGS)
            % Serialize MODEL to model.json, run line-cli on it and return the
            % parsed answer.
            %
            % Only the knobs line-cli actually honours are forwarded, and only
            % when the caller overrode the MATLAB default: an untouched option
            % lets the port apply its own SolverOptions default rather than
            % having this bridge's default imposed on it. KNOBS ARE ALSO GATED
            % BY METHOD NAME, because line-cli REFUSES an option the chosen solver
            % does not have (--tol on -s ba, --samples outside ssa, --cutoff
            % outside ctmc), so a solver whose default merely differs from the
            % generic one would otherwise be refused for an option nobody set.
            %
            % FLAGS is an optional cellstr of the analysis's OWN argv entries
            % (--tspan for a transient query, --node for a per-node one,
            % --notation for the ODE export). They are arguments of the CALL and
            % not settings of the solver, so the caller that knows the getter
            % assembles them.
            if nargin < 4 || isempty(analysis)
                analysis = 'avg';
            end
            if nargin < 5 || isempty(flags)
                flags = {};
            end
            binary = CPPLINE.findLineCli();
            token = CPPLINE.solverToken(solverName);

            tmpDir = tempname;
            if ~mkdir(tmpDir)
                line_error('LINE:external:FileSystem', 'CPPLINE', sprintf('could not create the temporary directory ''%s''.', tmpDir));
            end
            cleaner = onCleanup(@() CPPLINE.rmdirQuiet(tmpDir)); %#ok<NASGU>
            modelPath = fullfile(tmpDir, 'model.json');
            linemodel_save(model, modelPath);
            if exist(modelPath, 'file') ~= 2
                line_error('LINE:internal:Invariant', 'CPPLINE', 'linemodel_save did not write a model.json for the C++ solver.');
            end

            args = {'-f', modelPath, '-i', 'json', '-s', token, '-a', char(analysis), '-o', 'json'};
            args = [args, CPPLINE.optionFlags(options, token, solverName)];
            for k = 1:numel(flags)
                args{end+1} = char(flags{k}); %#ok<AGROW>
            end
            % THE BUDGET TRAVELS AS WHAT IS LEFT of the armed one (lineTimeoutArm),
            % so line-cli neither restarts the clock nor outlives the caller's
            % deadline; an unarmed getter sends its own finite options.timeout.
            % line-cli takes --timeout for every solver.
            budget = lineTimeoutRemaining();
            if ~isfinite(budget) && isstruct(options) && isfield(options, 'timeout') ...
                    && ~isempty(options.timeout) && isfinite(options.timeout)
                budget = options.timeout;
            end
            if isfinite(budget)
                args = [args, {'--timeout', CPPLINE.num2arg(max(budget, 1e-3))}];
            end
            results = CPPLINE.runLineCli(binary, args);
            % A run that stopped on that budget returns its interim answer and
            % says so with a top-level "timedOut": the caller's frame is tripped
            % so flagTimeout marks result.Avg.timedOut, as for any native solver.
            if isstruct(results) && isfield(results, 'timedOut') && isequal(results.timedOut, true)
                lineTimeoutTrip();
            end
        end

        function rmdirQuiet(d)
            % RMDIRQUIET  Best-effort recursive temp-directory removal.
            if exist(d, 'dir') == 7
                try %#ok<TRYNC>
                    rmdir(d, 's');
                end
            end
        end

        %% ---- non-average analyses ------------------------------------------

        function payload = analysisViaCpp(solverName, model, options, analysis, flags)
            % PAYLOAD = ANALYSISVIACPP(SOLVERNAME, MODEL, OPTIONS, ANALYSIS, FLAGS)
            % Run one non-average line-cli analysis and return ITS payload.
            %
            % Every line-cli answer is keyed by its own -a, so reading the key
            % back is also the check that the process answered the question that
            % was put: a payload arriving under another key is a wrong answer,
            % and taking whatever object came would turn that into wrong numbers
            % instead of an error.
            if nargin < 5
                flags = {};
            end
            results = CPPLINE.solveViaCpp(solverName, model, options, analysis, flags);
            key = char(analysis);
            if ~isstruct(results) || ~isfield(results, key)
                keys = {};
                if isstruct(results)
                    keys = fieldnames(results)';
                end
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf('line-cli did not answer -a %s (keys: %s).', ...
                    key, strjoin(keys, ', ')));
            end
            payload = results.(key);
            if ~isstruct(payload)
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf('line-cli''s -a %s payload is not an object.', key));
            end
        end

        function model = probeNetwork()
            % MODEL = PROBENETWORK()
            % A minimal but valid closed network, used only to ask a SolverLN
            % layer factory which solver class it builds. An adaptive factory
            % inspects the layer it is given, so an empty Network would not
            % survive the call.
            model = Network('probe');
            delay = Delay(model, 'ProbeDelay');
            queue = Queue(model, 'ProbeQueue', SchedStrategy.PS);
            jobclass = ClosedClass(model, 'ProbeClass', 1, delay);
            delay.setService(jobclass, Exp(1));
            queue.setService(jobclass, Exp(1));
            model.link(Network.serialRouting(delay, queue));
        end

    end
end
