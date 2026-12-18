function [data, engine] = solveCli(self, options, extraFlags)
% [DATA, ENGINE] = SOLVECLI(OPTIONS, EXTRAFLAGS)
%
% ENGINE names the runner that actually answered, 'cpp' for the native
% common/ldes binary and 'java' for "java -jar common/ldes.jar" (and for the
% REST server, which hosts the shaded Java engine). Which one runs is decided
% per call by the coverage rules below, not by options.lang, so the caller has
% no other way to report it -- and reporting 'java' unconditionally, as the
% banner used to, named the wrong engine on nearly every solve.
%
% Fully JSON-mediated LDES solve. Serializes the model natively to model.json
% (linemodel_save, no in-process Java object marshalling), runs the LDES engine
% as a subprocess exchanging only JSON ("solve model.json -o result.json"), and
% returns the jsondecode'd result struct. Returns [] on any failure.
%
% The engine is either the native C++ binary (common/ldes) or, failing that,
% "java -jar common/ldes.jar" (same shaded engine). No JPype/JLINE path remains.
%
% EXTRAFLAGS is an optional cellstr of additional CLI tokens, e.g.
% {'--timespan','0,100','--trajectory'} or {'--export-histogram'}.

if nargin < 3 || isempty(extraFlags)
    extraFlags = {};
end
data = [];
% Arm options.timeout (or draw on the caller's armed budget): the engine is
% handed what is LEFT of it, never the whole budget again.
timeoutGuard = lineTimeoutArm(struct('timeout', ldesOpt(options, 'timeout', Inf))); %#ok<NASGU> disarms on return
% The shaded Java engine is the safe default: it is what the REST server hosts
% and what every fallback lands on.
engine = 'java';

tmpDir = tempname;
if ~mkdir(tmpDir)
    return;
end
if isfield(options, 'keep') && options.keep
    % options.keep leaves the model.json/result.json exchange directory behind, as SolverJMT does
    line_printf('SolverLDES: keeping the model and result files in %s\n', tmpDir);
else
    cleaner = onCleanup(@() rmdirQuiet(tmpDir)); %#ok<NASGU>
end
modelPath = fullfile(tmpDir, 'model.json');
resultPath = fullfile(tmpDir, 'result.json');

% An uncapped OI/PAS station is refused by name BEFORE serializing, outside the
% try below so the refusal reaches the caller instead of a silent []; the writer
% itself still saves such a model.
ldes_require_finite_pas_buffers(self.model);

% Serialize the model to the CLI model.json format natively (no LINE2JLINE).
% No catch: a serializer failure used to return [] and surface only as
% "LDES engine returned no metrics", with the real cause at debug level.
linemodel_save(self.model, modelPath);
if exist(modelPath, 'file') ~= 2
    return;
end

% Remote engine, if options.rest_url names an LDES REST server. The container
% owns the engine in that case, so no local binary or jar is required.
restUrl = '';
if isfield(options, 'rest_url') && ~isempty(options.rest_url)
    restUrl = char(options.rest_url);
end

% Resolve the ordered engine command prefixes (native binary, then jar).
runners = {};
if isempty(restUrl)
    runners = SolverLDES.getLdesRunners(true);
    if isempty(runners)
        line_error('LINE:external:LDES', mfilename, ['No runnable LDES engine found (neither the native ' ...
            'common/ldes binary nor a Java runtime for common/ldes.jar).']);
    end
end

% see _kb/06-solver-catalog.md (Wrappers: LDES runner ordering vs engine coverage)
%
% common/ldes is the NATIVE C++ ENGINE as of 2026-08-01, not a GraalVM image of
% the Java one, so the old rule ("a flag the AOT image predates is IGNORED by
% it, so send it to the jar") no longer describes the risk. The C++ binary
% REFUSES what it cannot honour, by name and with a non-zero exit, so a
% misrouted run fails loudly instead of answering about a different model.
% The jar preference below was introduced for coverage: the response-time
% sample block and server breakdowns were once missing from the C++ engine.
% Both are now supported natively (commit 38e4cab462: `--respt-samples` in
% cpp/src/cli/ldes_cli.cpp, EV_BREAKDOWN in ldes_engine.h), so that reason no
% longer holds. The preference is kept unchanged for now and is a candidate to
% revisit (dropping it would send these runs to the C++ engine).
if numel(runners) > 1
    preferJar = false;
    % Result blocks once missing from the C++ engine. --respt-samples is now
    % honoured natively as well, so this reorder is retained, not required.
    % --trajectory came off this list on 2026-08-02: the C++ engine fills the
    % transient block and the state path now, verified against the jar.
    for fi = 1:numel(extraFlags)
        if ischar(extraFlags{fi}) && strcmp(extraFlags{fi}, '--respt-samples')
            preferJar = true;
            break;
        end
    end
    if ~preferJar && isa(self.model, 'Network') % a LayeredNetwork has no nodes
        for ni = 1:numel(self.model.nodes)
            nd = self.model.nodes{ni};
            % Server breakdowns: the C++ NetworkStruct now carries them
            % (breakdownparam) and the C++ engine simulates them (EV_BREAKDOWN);
            % the jar preference is retained, not required.
            if isa(nd, 'Station') && isprop(nd, 'breakdown') && ~isempty(nd.breakdown)
                preferJar = true;
                break;
            end
        end
    end
    % The LAYERED TRANSIENT (--timespan on a LayeredNetwork) is the jar's alone: the
    % native layered engine refuses it (ldes_cli.cpp), so the jar goes first.
    if ~preferJar && isa(self.model, 'LayeredNetwork') && hasFlag(extraFlags, '--timespan')
        preferJar = true;
    end
    if preferJar
        runners = runners(end:-1:1);
    end
end

% Flags shared across runners (mirror the Python-native flag set).
flags = sprintf('-s %d --seed %d', round(options.samples), round(options.seed));
if isfield(options, 'method') && (ischar(options.method) || isstring(options.method)) ...
        && ~strcmpi(char(options.method), 'default')
    flags = sprintf('%s --method %s', flags, char(options.method));
end
% Warm-start placement (station-major vector) via --initsol.
if isfield(options, 'init_sol') && ~isempty(options.init_sol)
    v = options.init_sol(:).';
    flags = sprintf('%s --initsol %s', flags, strjoin(arrayfun(@(x) num2str(x, '%.10g'), v, ...
        'UniformOutput', false), ','));
end
% Job-level initial state via --initjobs: rows ';'-separated, with the 1-based
% station and class indexes of the MATLAB API turned into the engine's 0-based ones.
if isfield(options, 'init_jobs') && ~isempty(options.init_jobs)
    J = double(options.init_jobs);
    J(:, 1:2) = J(:, 1:2) - 1;
    rows = cell(1, size(J, 1));
    for r = 1:size(J, 1)
        rows{r} = strjoin(arrayfun(@(x) num2str(x, '%.17g'), J(r, :), 'UniformOutput', false), ',');
    end
    flags = sprintf('%s --initjobs "%s"', flags, strjoin(rows, ';'));
end
if isfield(options, 'track_jobs') && ~isempty(options.track_jobs) && options.track_jobs
    flags = sprintf('%s --trackjobs', flags);
end
% Discrete-time (slotted) mode. --slotlength implies --slotted on the CLI side,
% but both are emitted when the length is non-default so the command line states
% the intent explicitly.
% The config spelling goes through LINE_SLOTTED_REQUEST, the reading SolverNC
% and SolverMAM share, so slotted=true and timescale='discrete' both reach the
% engine; timescale='auto' is continuous here, as in NC.
slottedOn = logical(ldesOpt(options, 'slotted', false)) || strcmp(line_slotted_request(options), 'discrete');
if slottedOn
    flags = sprintf('%s --slotted', flags);
    slotLen = ldesOpt(options, 'slotlength', 1);
    if slotLen ~= 1
        flags = sprintf('%s --slotlength %.10g', flags, slotLen);
    end
end
% Transient (warmup) filter and confidence-interval estimator. Only non-default
% values are emitted, so a default run keeps a minimal command line that an
% older AOT native binary still understands.
tranfilter = ldesOpt(options, 'tranfilter', 'mser5');
if ischar(tranfilter) || isstring(tranfilter)
    tranfilter = char(tranfilter);
    if ~strcmpi(tranfilter, 'mser5')
        flags = sprintf('%s --tranfilter %s', flags, tranfilter);
    end
end
warmupfrac = ldesOpt(options, 'warmupfrac', 0.2);
if isnumeric(warmupfrac) && isscalar(warmupfrac) && isfinite(warmupfrac) && warmupfrac ~= 0.2
    flags = sprintf('%s --warmupfrac %.10g', flags, warmupfrac);
end
% Equally spaced transient observation points over --timespan. It fixes the time
% grid of the trajectory only, not the event budget. Emitted only when given; both
% engines default to 1000.
tranobs = ldesOpt(options, 'tranobs', []);
if isnumeric(tranobs) && isscalar(tranobs) && isfinite(tranobs)
    if tranobs < 1
        line_error('LINE:input:Option', mfilename, 'options.config.tranobs must be a positive integer.');
    end
    flags = sprintf('%s --tranobs %d', flags, round(tranobs));
end
mserbatch = ldesOpt(options, 'mserbatch', 5);
if isnumeric(mserbatch) && isscalar(mserbatch) && mserbatch ~= 5
    flags = sprintf('%s --mserbatch %d', flags, round(mserbatch));
end
cimethod = ldesOpt(options, 'cimethod', 'obm');
if ischar(cimethod) || isstring(cimethod)
    cimethod = char(cimethod);
    if ~strcmpi(cimethod, 'obm')
        flags = sprintf('%s --cimethod %s', flags, cimethod);
    end
end
obmoverlap = ldesOpt(options, 'obmoverlap', 0.5);
if isnumeric(obmoverlap) && isscalar(obmoverlap) && isfinite(obmoverlap) && obmoverlap ~= 0.5
    flags = sprintf('%s --obmoverlap %.10g', flags, obmoverlap);
end
ciminbatch = ldesOpt(options, 'ciminbatch', 10);
if isnumeric(ciminbatch) && isscalar(ciminbatch) && ciminbatch ~= 10
    flags = sprintf('%s --ciminbatch %d', flags, round(ciminbatch));
end
ciminobs = ldesOpt(options, 'ciminobs', 100);
if isnumeric(ciminobs) && isscalar(ciminobs) && ciminobs ~= 100
    flags = sprintf('%s --ciminobs %d', flags, round(ciminobs));
end
spectralfrac = ldesOpt(options, 'spectrallowfreqfrac', 0.25);
if isnumeric(spectralfrac) && isscalar(spectralfrac) && isfinite(spectralfrac) && spectralfrac ~= 0.25
    flags = sprintf('%s --spectrallowfreqfrac %.10g', flags, spectralfrac);
end
% Convergence-based stopping. The tolerance is options.config.cnvgtol, the field
% SolverOptions declares for LDES; it is not options.iter_tol, which is the
% fixed-point tolerance of the analytical solvers and has an unrelated default.
if logical(ldesOpt(options, 'cnvgon', false))
    flags = sprintf('%s --cnvgon', flags);
    cnvgtol = ldesOpt(options, 'cnvgtol', 0.05);
    if isnumeric(cnvgtol) && isscalar(cnvgtol) && isfinite(cnvgtol) && cnvgtol ~= 0.05
        flags = sprintf('%s --cnvgtol %.10g', flags, cnvgtol);
    end
    cnvgbatch = ldesOpt(options, 'cnvgbatch', 20);
    if isnumeric(cnvgbatch) && isscalar(cnvgbatch) && cnvgbatch ~= 20
        flags = sprintf('%s --cnvgbatch %d', flags, round(cnvgbatch));
    end
    cnvgchk = ldesOpt(options, 'cnvgchk', 0);
    if isnumeric(cnvgchk) && isscalar(cnvgchk) && cnvgchk ~= 0
        flags = sprintf('%s --cnvgchk %d', flags, round(cnvgchk));
    end
end
% Independent replications and the worker pool that runs them. Emitted here for
% every analysis, steady-state included; runTransientJson no longer adds them.
% A caller that already supplied the flag through extraFlags wins.
%
% METHOD='PARALLEL' IS A REPLICATION COUNT, not a separate engine. The engine's
% parallel analyzer is selected by --replications > 1 and by nothing else, in
% every codebase, so the method name has to resolve to one: it takes the count
% the caller supplied, and 8 when there is none -- the same default
% solver_ssa_analyzer_parallel.m uses for config.nreplicas. Without this the
% name was advertised and inert, which is what it was in the JAR. 'para' is
% the short spelling of 'parallel', as in SolverSSA.
% The count is resolved in private/ldesReplications.m, which getPerctRespT
% also reads to choose FQUEST (one run) or FIRQUEST (R >= 2).
reps = ldesReplications(options);
if isnumeric(reps) && isscalar(reps) && reps > 1 && ~hasFlag(extraFlags, '--replications')
    flags = sprintf('%s --replications %d', flags, round(reps));
    nthreads = ldesOpt(options, 'numthreads', []);
    if isnumeric(nthreads) && isscalar(nthreads) && nthreads > 0 ...
            && ~hasFlag(extraFlags, '--numthreads')
        flags = sprintf('%s --numthreads %d', flags, round(nthreads));
    end
end
% Cooperative wall-clock budget: the REMAINING time of the armed budget. The
% engine's event loop checks it and stops early with stoppingReason='max_time',
% returning the interim estimates; the hard bound is lineTimeoutKillPrefix
% below, which kills the subprocess only when it overruns that by a grace.
remaining = lineTimeoutRemaining();
if isfinite(remaining) && ~hasFlag(extraFlags, '--maxtime')
    % At least 1 ms: a zero --maxtime is read as "no limit" by the engine.
    flags = sprintf('%s --maxtime %.10g', flags, max(remaining, 1e-3));
end
for i = 1:numel(extraFlags)
    flags = sprintf('%s %s', flags, extraFlags{i});
end

% Remote engine: POST the same model.json and flags the CLI would have used.
if ~isempty(restUrl)
    data = solveRest(restUrl, modelPath, flags, remaining);
    raiseEngineWarnings(data);
    tripOnMaxTime(data);
    return;
end

% Try each runner in order; the native binary may lack some reflective features
% (e.g. fork-join MMT serialization), so fall through to the JVM jar on failure.
lastOut = '';
% A refusal by name (LINE:unsupported:*) from any runner is the answer: a later
% runner failing for another reason must not hide it behind a generic id.
refusalId = '';
refusalOut = '';
for ri = 1:numel(runners)
    if exist(resultPath, 'file') == 2
        delete(resultPath);
    end
    killPrefix = lineTimeoutKillPrefix(HARD_GRACE);
    cmd = sprintf('%s%s solve "%s" -o "%s" %s', killPrefix, runners{ri}, modelPath, resultPath, flags);
    % `-jar` (ldes.jar) or the LdesCLI class name (jline.jar) marks a JVM
    % runner; the native binary is invoked as a bare path.
    isJvm = contains(runners{ri}, '-jar') || contains(runners{ri}, 'jline.cli.LdesCLI');
    if ~isJvm
        cmd = withoutMatlabLibs(cmd);
    end
    [status, cmdout] = system([cmd ' 2>&1']);
    lastOut = cmdout;
    if lineTimeoutKilled(status, killPrefix)
        % No result document exists, so there is no interim answer to return.
        line_error('LINE:numerical:Timeout', mfilename, sprintf(['The LDES engine overran the ' ...
            'wall-clock time budget (options.timeout) by more than %ds and was killed.'], HARD_GRACE));
    end
    if status == 0 && exist(resultPath, 'file') == 2
        if isJvm
            engine = 'java';
        else
            engine = 'cpp';
        end
        try
            data = jsondecode(fileread(resultPath));
        catch ME
            line_error('LINE:external:LDES', mfilename, sprintf('LDES result JSON parse failed: %s', ME.message));
        end
        if isstruct(data) && isfield(data, 'error')
            line_error(ldesErrorId(data, ''), mfilename, sprintf('LDES engine error: %s', data.error));
        end
        raiseEngineWarnings(data);
        tripOnMaxTime(data);
        return;
    end
    rid = ldesErrorId(struct(), cmdout);
    % A timeout is final: the runner spent the wall-clock budget, so the next
    % one would start with none left (the layered engine raises it when the
    % clock stopped the run before anything was measured past the warmup).
    if line_error_is_terminal(MException(rid, '%s', cmdout))
        line_error(rid, mfilename, 'LDES engine failed: %s', strtrim(cmdout));
    end
    if isempty(refusalId) && strncmp(rid, 'LINE:unsupported:', 17)
        refusalId = rid;
        refusalOut = strtrim(cmdout);
    end
    % A fallback is not a detail: the two engines consume the routing stream
    % differently, so answering from the next runner silently changes a seeded
    % sample path and, with it, any golden recorded against the first one.
    line_warning(mfilename, sprintf(['LDES runner %d/%d failed (status=%d): %s\n' ...
        'Falling back to the next engine; a seeded run may not reproduce a ' ...
        'golden recorded against the first.'], ri, numel(runners), status, strtrim(cmdout)));
end

if ~isempty(refusalId)
    line_error(refusalId, mfilename, sprintf('LDES engine refused the model: %s', refusalOut));
end
line_error(ldesErrorId(struct(), lastOut), mfilename, sprintf('LDES engine failed on all %d runner(s): %s', ...
    numel(runners), lastOut));
end

function id = ldesErrorId(data, text)
% ID = LDESERRORID(DATA, TEXT)
%
% The error-vocabulary id of an engine failure: the 'errorId' the ldes-result
% JSON carries, else the '[<id>]' the CLI prints in TEXT, else LINE:external:LDES.
id = '';
if isstruct(data) && isfield(data, 'errorId') && ischar(data.errorId)
    id = data.errorId;
end
if isempty(regexp(id, '^LINE:(unsupported|numerical|input|external|internal):[A-Za-z][A-Za-z0-9_]*$', 'once'))
    id = line_error_foreign_id(MException('ldes:stderr', '%s', text));
end
if isempty(id)
    id = 'LINE:external:LDES';
end
end

function data = solveRest(restUrl, modelPath, flags, remaining)
% DATA = SOLVEREST(RESTURL, MODELPATH, FLAGS, OPTIONS)
%
% Solve through an LDES REST server (the imperialqore/ldes container). The wire
% format is the same model.json the CLI reads and the same ldes-result document
% it writes, so the returned struct is identical to the subprocess path for a
% fixed seed and sample count.

url = regexprep(char(restUrl), '/+$', '');
if isempty(regexp(url, '/api/v\d+/solve$', 'once'))
    url = [url '/api/v1/solve'];
end

req = struct();
req.model = struct('content', fileread(modelPath), 'base64', false);
% The server accepts the CLI long-form flags verbatim; values never contain
% whitespace, so a whitespace split reproduces the argument vector exactly.
tokens = strsplit(strtrim(flags));
tokens = tokens(~cellfun(@isempty, tokens));
req.flags = tokens;

% The server stops the engine itself at --maxtime; the HTTP timeout only has to
% outlast that by the grace. Without a budget there is no deadline at all.
timeout = Inf;
if isfinite(remaining)
    timeout = remaining + HARD_GRACE;
end
wopts = weboptions('MediaType', 'application/json', 'ContentType', 'json', ...
    'RequestMethod', 'post', 'Timeout', timeout);

try
    resp = webwrite(url, req, wopts);
catch ME
    id = 'LINE:external:LDES';
    if lineTimeoutExceeded()
        id = 'LINE:numerical:Timeout';
    end
    failure = MException(id, 'LDES REST request to %s failed: %s', url, ME.message);
    throw(addCause(failure, ME));
end

if ~isstruct(resp) || ~isfield(resp, 'status')
    line_error('LINE:external:LDES', mfilename, sprintf('LDES REST server at %s returned an unexpected payload.', url));
end
if ~strcmpi(resp.status, 'ok')
    msg = 'unspecified error';
    if isfield(resp, 'message') && ~isempty(resp.message)
        msg = resp.message;
    end
    detail = '';
    if isfield(resp, 'stderr') && ~isempty(resp.stderr)
        detail = sprintf(' Engine stderr: %s', strtrim(resp.stderr));
    end
    line_error(ldesErrorId(resp, [msg detail]), mfilename, 'LDES REST solve failed: %s.%s', msg, detail);
end

data = resp.result;
if isstruct(data) && isfield(data, 'error')
    line_error(ldesErrorId(data, ''), mfilename, sprintf('LDES engine error: %s', data.error));
end
end

function g = HARD_GRACE()
% Seconds a subprocess may overrun its --maxtime (serialization, JVM start,
% writing result.json) before it is killed as unresponsive.
g = 30;
end

function tripOnMaxTime(data)
% An engine that stopped on --maxtime returned interim estimates: mark the
% armed budget tripped so the analyzer flags Avg.timedOut (flagTimeout).
if isstruct(data) && isfield(data, 'stoppingReason') && strcmp(data.stoppingReason, 'max_time')
    lineTimeoutTrip();
end
end

function cmd = withoutMatlabLibs(cmd)
% CMD = WITHOUTMATLABLIBS(CMD)
% Wrap CMD so it runs with MATLAB's own runtime directories stripped out of
% LD_LIBRARY_PATH. Only the native binary is wrapped; the jar runner is
% MATLAB's own JRE and wants those directories. Left the native LDES binary
% dying with "GLIBCXX_3.4.32 not found", after which the caller silently fell
% back to the JVM jar, which samples a DIFFERENT path on a model whose routing
% draws. Shared with the lang='cpp' bridge; see line_native_env.
cmd = [line_native_env() cmd];
end

function rmdirQuiet(d)
% RMDIRQUIET Remove directory d and contents, ignoring errors.
try
    if exist(d, 'dir')
        rmdir(d, 's');
    end
catch
end
end

function v = ldesOpt(options, name, default)
% V = LDESOPT(OPTIONS, NAME, DEFAULT)
% Read an LDES option under either spelling. SolverOptions declares the engine
% knobs under options.config, but a caller may set the flat field, and
% Solver.parseOptions replaces the defaults wholesale when the caller passes its
% own struct, so neither spelling can be assumed present.
v = default;
if isfield(options, name) && ~isempty(options.(name))
    v = options.(name);
elseif isfield(options, 'config') && isstruct(options.config) ...
        && isfield(options.config, name) && ~isempty(options.config.(name))
    v = options.config.(name);
end
end

function raiseEngineWarnings(data)
% RAISEENGINEWARNINGS(DATA)
% Re-raise the engine's own warnings (ldes-result key 'warnings'), which the
% subprocess prints to a console this client discards, e.g. a parallel pool
% that timed out and averaged fewer replications than requested.
if ~isstruct(data) || ~isfield(data, 'warnings') || isempty(data.warnings)
    return;
end
w = cellstr(data.warnings);
for i = 1:numel(w)
    line_warning(mfilename, '%s', w{i});
end
end

function tf = hasFlag(extraFlags, flag)
% TF = HASFLAG(EXTRAFLAGS, FLAG)
% True if the caller already supplied FLAG among the extra CLI tokens.
tf = false;
for i = 1:numel(extraFlags)
    if (ischar(extraFlags{i}) || isstring(extraFlags{i})) ...
            && strcmp(char(extraFlags{i}), flag)
        tf = true;
        return;
    end
end
end

