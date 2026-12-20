function [runtime, tranSysState, tranSync] = runAnalyzer(self, options)
% [RUNTIME, TRANSYSSTATE] = RUNANALYZER()
%
% Run the LDES solver on the queueing network model.
%
% Communication with the LDES engine is fully JSON-mediated: the model is
% serialized to model.json (linemodel_save) and the engine is run as a
% subprocess ("solve model.json -o result.json"); the result JSON is parsed
% back here. No in-process Java object marshalling (JPype/JLINE) is used for
% any model: since 2026-11-14 a LayeredNetwork takes the same route, answered
% by the layered ldes-result document (self.result.LN).

T0 = tic;
if nargin < 2
    options = self.getOptions;
end

% options.events (DES event budget) overrides options.samples when set;
% samples remains accepted as a deprecated alias for the event budget.
if isfield(options,'events') && ~isempty(options.events) && isfinite(options.events) && options.events > 0
    options.samples = round(options.events);
end

tranSysState = [];
tranSync = [];

if isa(self.model, 'LayeredNetwork')
    % The gate's own sentence before the backend's: ldes_ln_refusal is what
    % supports() asks, so a refusal reads the same here as in model.help.
    [whyln, whylnId] = ldes_ln_refusal(self.model);
    if ~isempty(whyln)
        line_error(whylnId, mfilename, whyln);
    end
    % JSON-mediated like a Network (2026-11-14): linemodel_save writes the
    % LayeredNetwork document, the engine (common/ldes, else ldes.jar) answers
    % with the LAYERED ldes-result of LDESResultIO.saveLN / ln_result_json,
    % whose vectors run over the LQN element index space.
    timeoutGuard = lineTimeoutArm(options); %#ok<NASGU>
    extraFlags = {};
    if isfield(options, 'respt_samples') && options.respt_samples
        extraFlags = {'--respt-samples'};
    end
    % A finite timespan asks for the LAYERED TRANSIENT (2026-12-14, ldes.jar only):
    % the document then carries a `transient` block, parsed into LN.Tran.
    lnTransient = isfield(options, 'timespan') && numel(options.timespan) >= 2 && ...
        isfinite(options.timespan(2));
    if lnTransient
        extraFlags = [extraFlags, {'--timespan', ...
            sprintf('%.10g,%.10g', max(0, options.timespan(1)), options.timespan(2)), '--trajectory'}];
    end
    LineConsole.step('serializing the layered model to JSON and running the LDES engine');
    [data, engine] = self.solveCli(options, extraFlags);
    self.options.lang = engine;
    if ~isstruct(data) || ~isfield(data, 'metrics')
        line_error('LINE:external:LDES', mfilename, 'LDES engine returned no metrics.');
    end
    if ~isfield(data, 'modelType') || ~strcmp(data.modelType, 'LayeredNetwork')
        line_error('LINE:external:LDES', mfilename, ['The LDES engine answered a LayeredNetwork with a ' ...
            'non-layered result document.']);
    end
    self.result.LN = parseLayered(data);
    self.flagTimeout(options);
    runtime = toc(T0);
    self.result.runtime = runtime;
    return
end

verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return
% The engine stops on --maxtime inside solveCli, whose frame passes the trip up
% to this one, so flagTimeout below sees it after the result has been parsed.
timeoutGuard = lineTimeoutArm(options); %#ok<NASGU> disarms options.timeout on return
Solver.resetRandomGeneratorSeed(options.seed);

line_debug('LDES solver starting: samples=%d, seed=%d', options.samples, options.seed);

ldes_require_finite_pas_buffers(self.model);   % ahead of getStruct's generic PAS refusal
sn = self.model.getStruct;
M = sn.nstations;
R = sn.nclasses;
[confintEnabled, ~] = Solver.parseConfInt(options.confint);

isTransient = isfield(options, 'timespan') && numel(options.timespan) >= 2 && ...
              isfinite(options.timespan(2));

extraFlags = {};
if isTransient
    extraFlags = {'--timespan', ...
        sprintf('%.10g,%.10g', options.timespan(1), options.timespan(2)), ...
        '--trajectory'};
    % Ensemble transient: a single realization is not the transient mean
    % E[N](t) (no time-ergodicity at fixed t). When replications > 1 is
    % requested, drive the engine's parallel analyzer via --replications so
    % the per-bucket QNt/UNt/TNt are averaged across independent replications.
    % Read from options.replications or options.config.replications; default
    % (absent/<=1) keeps the single-path run.
    reps = 0;
    if isfield(options, 'replications') && ~isempty(options.replications)
        reps = options.replications;
    elseif isfield(options, 'config') && isfield(options.config, 'replications') ...
            && ~isempty(options.config.replications)
        reps = options.config.replications;
    end
    if reps > 1
        extraFlags{end+1} = '--replications';
        extraFlags{end+1} = sprintf('%d', round(reps));
        if isfield(options, 'config') && isfield(options.config, 'numthreads') ...
                && ~isempty(options.config.numthreads) && options.config.numthreads > 0
            extraFlags{end+1} = '--numthreads';
            extraFlags{end+1} = sprintf('%d', round(options.config.numthreads));
        end
    end
end

LineConsole.step('serializing the model to JSON and running the LDES engine');
[data, engine] = self.solveCli(options, extraFlags);
LineConsole.substep('engine that answered: %s', engine);
% NAME THE ENGINE THAT ANSWERED. The constructor pins options.lang='java' to
% keep this solver off the JLINE/CPPLINE dispatch (getAvg.m and getAvgTable.m
% exclude SolverLDES by name for the same reason), but the banner prints
% options.lang, so every solve claimed 'java' while common/ldes -- the NATIVE
% C++ engine since 2026-08-01 -- was what actually ran. Set after the solve, so
% the dispatch decisions upstream are untouched.
self.options.lang = engine;
if ~isstruct(data) || ~isfield(data, 'metrics')
    line_error('LINE:external:LDES', mfilename, 'LDES engine returned no metrics.');
end

LineConsole.step('parsing the LDES result document');
if isTransient
    parseTransient(self, data, M, R, options);
else
    parseSteady(self, data, sn, M, R, confintEnabled, options);
end
% The job-level end state (--trackjobs / --initjobs), back in 1-based indexes.
if isfield(data, 'jobState')
    self.result.finalJobs = ldesJobRows(data.jobState.finalJobs, 8, [1 2]);
    self.result.jobDepartures = ldesJobRows(data.jobState.jobDepartures, 4, [2 3]);
end
% After the parse: setAvgResults resets Avg.timedOut, and a run the engine cut
% short on the time budget returned interim estimates.
self.flagTimeout(options);

runtime = toc(T0);
end

function LN = parseLayered(data)
% LN = PARSELAYERED(DATA) the layered ldes-result as row vectors over the
% 1-based LQN element index (the engine's 0-based element i is MATLAB's i+1).
dims = data.dimensions;
LN = struct();
for k = {'nidx','nhosts','ntasks','nentries','nacts','ncalls','tshift','eshift','ashift'}
    LN.(k{1}) = double(dims.(k{1}));
end
LN.names = cellstr(dims.names(:)');
for k = {'QLN','ULN','RLN','WLN','TLN','ALN','ZLN','UCallLN','TCallLN','UEntryClassLN'}
    LN.(k{1}) = lnVec(data.metrics, k{1});
end
LN.CI = struct();
if isfield(data, 'confidenceIntervals')
    for k = {'QLNCI','ULNCI','RLNCI','TLNCI'}
        LN.CI.(k{1}) = ldesJson2matRaw(data.confidenceIntervals, k{1});
    end
end
LN.cacheMetrics = [];
if isfield(data, 'cacheMetrics') && ~isempty(data.cacheMetrics)
    cm = data.cacheMetrics;
    if iscell(cm), cm = [cm{:}]; end
    for c = 1:numel(cm)  % task and item-entry indexes to 1-based
        cm(c).cacheTaskIdx = cm(c).cacheTaskIdx + 1;
        cm(c).itemEntryIdx = cm(c).itemEntryIdx + 1;
    end
    LN.cacheMetrics = cm;
end
LN.entryRespTimeSamples = {};
if isfield(data, 'entryRespTimeSamples')
    s = data.entryRespTimeSamples;
    if ~iscell(s) % jsondecode packs equal-length lists into a matrix
        s = num2cell(s, 2);
    end
    LN.entryRespTimeSamples = cellfun(@(x) double(x(:)), s(:), 'UniformOutput', false);
end
% The layered transient block (--timespan): t, and [ntimes x nidx] series whose
% ROW is the instant and COLUMN the element (1-based here, as LN.QLN). ULNt is raw
% like ULN; the *CI matrices are half-widths across LN.Tran.replications paths.
LN.Tran = [];
if isfield(data, 'transient') && ~isempty(data.transient)
    tr = data.transient;
    Tran = struct();
    Tran.t = ldesJson2matRaw(tr, 't');
    Tran.t = Tran.t(:);
    Tran.replications = 1;
    if isfield(tr, 'replications') && ~isempty(tr.replications)
        Tran.replications = double(tr.replications);
    end
    nt = numel(Tran.t);
    for k = {'QLNt','ULNt','TLNt','QLNtCI','ULNtCI','TLNtCI'}
        M = ldesJson2matRaw(tr, k{1});
        if ~isempty(M) && size(M, 1) ~= nt && size(M, 2) == nt
            M = M';  % one time point per row, whatever jsondecode packed
        end
        Tran.(k{1}) = M;
    end
    LN.Tran = Tran;
end
end

function v = lnVec(blk, key)
% a metric vector as a 1 x n double row, null (NaN) kept, absent as []
v = ldesJson2matRaw(blk, key);
v = v(:)';
end

function M = ldesJson2matRaw(blk, key)
% a jsondecode'd matrix (JSON null -> NaN) or [] when absent / null
if ~isfield(blk, key) || isempty(blk.(key))
    M = [];
    return
end
M = ldesJson2mat(blk.(key));
end

function X = ldesJobRows(v, ncols, idxcols)
% X = LDESJOBROWS(V, NCOLS, IDXCOLS) decodes a jobState block, whose empty
% form jsondecodes to [], and shifts its index columns to 1-based.
if isempty(v)
    X = zeros(0, ncols);
    return
end
if iscell(v)
    X = cell2mat(cellfun(@(r) double(r(:)'), v(:), 'UniformOutput', false));
else
    X = double(v);
end
if isvector(X) && numel(X) == ncols
    X = X(:)';  % one row
end
X(:, idxcols) = X(:, idxcols) + 1;
end

% =========================================================================

function parseSteady(self, data, sn, M, R, confintEnabled, options)
% PARSESTEADY Marshal steady-state result JSON onto the solver.

QN = ldesJson2mat(data.metrics.QN, M, R);
UN = ldesJson2mat(data.metrics.UN, M, R);
RN = ldesJson2mat(data.metrics.RN, M, R);
TN = ldesJson2mat(data.metrics.TN, M, R);
AN = ldesJson2mat(data.metrics.AN, M, R);
WN = ldesJson2mat(data.metrics.WN, M, R);
CN = ldesJson2mat(data.metrics.CN, 1, R);
XN = ldesJson2mat(data.metrics.XN, 1, R);
if isempty(QN)
    line_error('LINE:external:LDES', 'runAnalyzer', 'LDES result metrics could not be parsed.');
end

% A closed chain must conserve its population in the reported queue lengths.
% Engine builds that drop blocked closed jobs at a finite-capacity station
% (pre-guard ldes.jar) leak population silently, and the reported means then
% describe a different model. Surface it here, at the wrapper, so a stale
% engine cannot fail silently. FCR models are excluded: a WAITQ waiter is
% parked outside the station rows and would trip the check spuriously. Fork-join
% models are excluded too: a forked job is counted once per sibling task, so the
% rows sum to more than the population by construction (JMT reports the same).
% So are Petri nets with a transition mode that does not conserve a class (an
% AND-fork or AND-join mode, a token minted or destroyed, as LQN2PN generates).
if sn.nregions == 0 && ~any(sn.nodetype == NodeType.Fork) && ~spnChangesTokenCount(sn)
    for nc = 1:sn.nchains
        inchain = find(sn.chains(nc,:));
        njobs_chain = sum(sn.njobs(inchain));
        if isfinite(njobs_chain) && njobs_chain > 0
            qtot = sum(sum(QN(:,inchain), 'omitnan'));
            if abs(qtot - njobs_chain) > max(0.05*njobs_chain, 0.05)
                line_warning(mfilename, sprintf(['LDES returned %.3f jobs for closed chain %d, whose population is %g: ' ...
                    'the engine dropped blocked jobs at a finite-capacity station, so these averages describe a different ' ...
                    'model. Use SolverCTMC/SolverSSA for capped closed networks, or rebuild common/ldes.jar.\n'], ...
                    qtot, nc, njobs_chain));
            end
        end
    end
end

% Fork-Join quorum sibling-drop rate (station-indexed), folded into
% getAvgLossTable at the Join rows. Absent unless the model has a quorum Join.
DropRateJoin = ldesJson2mat(ldesGetField(data.metrics, 'DropRateJoin', []), M, R);
if ~isempty(DropRateJoin)
    self.result.DropRateJoin = DropRateJoin;
end

if isfield(data, 'runtime') && isscalar(data.runtime) && isnumeric(data.runtime)
    runtime = data.runtime;
else
    runtime = 0;
end

% Finite capacity region (FCR) metrics: append region rows after the stations.
F = sn.nregions;
WeightNfcr = [];
MemOccNfcr = [];
if F > 0 && isfield(data, 'fcr')
    fcr = data.fcr;
    QNfcr = ldesJson2mat(ldesGetField(fcr, 'QNfcr', []), F, R);
    UNfcr = ldesJson2mat(ldesGetField(fcr, 'UNfcr', []), F, R);
    RNfcr = ldesJson2mat(ldesGetField(fcr, 'RNfcr', []), F, R);
    TNfcr = ldesJson2mat(ldesGetField(fcr, 'TNfcr', []), F, R);
    WNfcr = ldesJson2mat(ldesGetField(fcr, 'WNfcr', []), F, R);
    if ~isempty(QNfcr)
        ANfcr = NaN(F, R);  % arrival rate not applicable to FCR rows
        QN = [QN; QNfcr];
        UN = [UN; UNfcr];
        RN = [RN; RNfcr];
        TN = [TN; TNfcr];
        WN = [WN; WNfcr];
        AN = [AN; ANfcr];
        WeightNfcr = ldesJson2mat(ldesGetField(fcr, 'WeightNfcr', []), F, R);
        MemOccNfcr = ldesJson2mat(ldesGetField(fcr, 'MemOccNfcr', []), F, R);
        if isempty(WeightNfcr), WeightNfcr = zeros(F, R); end
        if isempty(MemOccNfcr), MemOccNfcr = zeros(F, R); end
        % Region carried throughput and drop rate for getAvgRegionLossTable.
        DropRateNfcr = ldesJson2mat(ldesGetField(fcr, 'DropRateNfcr', []), F, R);
        if isempty(DropRateNfcr), DropRateNfcr = zeros(F, R); end
        self.result.FCR.TNfcr = TNfcr;
        self.result.FCR.DropRateNfcr = DropRateNfcr;
    end
end

if options.verbose
    if LineConsole.isActive()
        LineConsole.substep('sample path of %d samples drawn', options.samples);
    else
        line_printf('LDES samples: %8d\n', options.samples);
    end
end

self.setAvgResults(QN, UN, RN, TN, AN, WN, CN, XN, runtime, options.method, options.samples);

% Fork-join section metrics for getAvgFJ, from the "forkJoin" block: one row per
% Fork/Join pair (named by "forks"/"joins"), one column per class.
self.result.FJ = ldesParseForkJoin(data, sn, R);

% FCR-only weighted-occupation (Total Weight) and memory-occupation metrics:
% NaN at station rows, populated at the FCR rows (M+1 .. M+F).
self.result.Avg.Weight = NaN(M + F, R);
self.result.Avg.MemOcc = NaN(M + F, R);
if F > 0 && ~isempty(WeightNfcr)
    self.result.Avg.Weight(M+1:M+F, :) = WeightNfcr;
    self.result.Avg.MemOcc(M+1:M+F, :) = MemOccNfcr;
end

% Marshal cache hit/miss/latency from the result JSON onto the Cache nodes.
% Clear any stale split first, then set each field independently so a single
% missing field does not discard the others (order-independence).
haveCacheMetrics = isfield(data, 'cacheMetrics');
for ind = 1:sn.nnodes
    if sn.nodetype(ind) == NodeType.Cache
        mcache = self.model.nodes{ind};
        mcache.setResultHitProb(sparse([]));
        mcache.setResultMissProb(sparse([]));
        mcache.setResultDelayedHitProb(sparse([]));
        mcache.setResultResidT(sparse([]));
        mcache.setResultListCost([]);
        if haveCacheMetrics
            cname = matlab.lang.makeValidName(char(mcache.getName()));
            if isfield(data.cacheMetrics, cname)
                cm = data.cacheMetrics.(cname);
                hp  = ldesJson2mat(ldesGetField(cm, 'hit', []), [], []);
                mp  = ldesJson2mat(ldesGetField(cm, 'miss', []), [], []);
                dhp = ldesJson2mat(ldesGetField(cm, 'delayed', []), [], []);
                lp  = ldesJson2mat(ldesGetField(cm, 'latency', []), [], []);
                hpl = ldesJson2mat(ldesGetField(cm, 'hitList', []), [], []);
                ip  = ldesJson2mat(ldesGetField(cm, 'itemProb', []), [], []);
                lc  = ldesJson2mat(ldesGetField(cm, 'listCost', []), [], []);
                if ~isempty(hp),  mcache.setResultHitProb(hp);         end
                if ~isempty(mp),  mcache.setResultMissProb(mp);        end
                if ~isempty(dhp), mcache.setResultDelayedHitProb(dhp); end
                if ~isempty(lp),  mcache.setResultResidT(lp);          end
                if ~isempty(hpl), mcache.setResultHitProbList(hpl);    end
                if ~isempty(ip),  mcache.setResultItemProb(ip);        end
                if ~isempty(lc),  mcache.setResultListCost(lc);        end
            end
        end
    end
end

% Confidence intervals (the result JSON always carries them when requested).
if confintEnabled && isfield(data, 'confidenceIntervals')
    ci = data.confidenceIntervals;
    QNCI = ldesJson2mat(ldesGetField(ci, 'QNCI', []), M, R);
    UNCI = ldesJson2mat(ldesGetField(ci, 'UNCI', []), M, R);
    RNCI = ldesJson2mat(ldesGetField(ci, 'RNCI', []), M, R);
    TNCI = ldesJson2mat(ldesGetField(ci, 'TNCI', []), M, R);
    ANCI = ldesJson2mat(ldesGetField(ci, 'ANCI', []), M, R);
    WNCI = ldesJson2mat(ldesGetField(ci, 'WNCI', []), M, R);
    self.setAvgResultsCI(QNCI, UNCI, RNCI, TNCI, ANCI, WNCI, [], []);
    % HOW LONG THE RUN SHOULD HAVE BEEN, when the caller asked for it. The
    % engine's half-width at the configured confidence over the events it ran
    % pins the ASYMPTOTIC variance, which is the quantity a run length is
    % planned from -- not the stationary variance, which on M/M/1 differs from
    % it by a factor blowing up like (1-rho)^-2.
    if isfield(options,'config') && isstruct(options.config) ...
            && isfield(options.config,'runLengthPlan') && ~isempty(options.config.runLengthPlan)
        spec = options.config.runLengthPlan;
        relprecision = 0.05;
        [~, confidence] = Solver.parseConfInt(options.confint);
        if isstruct(spec)
            if isfield(spec,'relprecision') && ~isempty(spec.relprecision)
                relprecision = spec.relprecision;
            end
            if isfield(spec,'confidence') && ~isempty(spec.confidence)
                confidence = spec.confidence;
            end
        elseif isnumeric(spec) && isscalar(spec) && spec > 0
            relprecision = spec;
        end
        % The ACTUAL number of events simulated where the engine reports it,
        % not the budget: LDES stops early on convergence, and planning from a
        % budget it never spent would overstate N and so overstate sigma^2.
        used = 0;
        if isfield(data,'totalSimulatedEvents') && data.totalSimulatedEvents > 0
            used = data.totalSimulatedEvents;
        elseif isfield(data,'events') && data.events > 0
            used = data.events;
        elseif isfield(options,'samples')
            used = options.samples;
        end
        if used > 0
            self.result.runLengthPlan = sim_runlength_plan(self.result.Avg.Q, QNCI, used, ...
                'relprecision', relprecision, 'confidence', confidence);
        end
    end
end
end

% =========================================================================

function parseTransient(self, data, M, R, options)
% PARSETRANSIENT Marshal the transient trajectory JSON onto the solver.
% data.transient carries t (time vector) and QNt/UNt/TNt as nested
% [station][class] arrays, each an (nTimePoints x 2) [value, time] matrix.

runtime = 0;
if isfield(data, 'runtime') && isscalar(data.runtime) && isnumeric(data.runtime)
    runtime = data.runtime;
end

if ~isfield(data, 'transient') || isempty(data.transient) || ~isfield(data.transient, 't')
    if options.verbose
        line_printf('LDES transient analysis produced no trajectory.\n');
    end
    return;
end
tran = data.transient;

QNt = ldesTrajCell(ldesGetField(tran, 'QNt', []), M, R);
UNt = ldesTrajCell(ldesGetField(tran, 'UNt', []), M, R);
TNt = ldesTrajCell(ldesGetField(tran, 'TNt', []), M, R);
RNt = cell(M, R);  % response-time transient not computed by LDES
CNt = cell(1, R);
XNt = cell(1, R);
% Empty cells become scalar NaN so downstream indexing (getTranAvg) is uniform.
for ist = 1:M
    for r = 1:R
        if isempty(QNt{ist, r}), QNt{ist, r} = NaN; end
        if isempty(UNt{ist, r}), UNt{ist, r} = NaN; end
        if isempty(TNt{ist, r}), TNt{ist, r} = NaN; end
        RNt{ist, r} = NaN;
    end
end
for r = 1:R
    CNt{1, r} = NaN;
    XNt{1, r} = NaN;
end

self.setTranAvgResults(QNt, UNt, RNt, TNt, CNt, XNt, runtime);

% Steady-state estimates from the final transient values.
QN = NaN(M, R); UN = NaN(M, R); RN = NaN(M, R); TN = NaN(M, R);
WN = NaN(M, R); AN = NaN(M, R); CN = NaN(1, R); XN = NaN(1, R);
for ist = 1:M
    for r = 1:R
        if ~isscalar(QNt{ist, r}) && ~isnan(QNt{ist, r}(end, 1))
            QN(ist, r) = QNt{ist, r}(end, 1);
        end
        if ~isscalar(UNt{ist, r}) && ~isnan(UNt{ist, r}(end, 1))
            UN(ist, r) = UNt{ist, r}(end, 1);
        end
        if ~isscalar(TNt{ist, r}) && ~isnan(TNt{ist, r}(end, 1))
            TN(ist, r) = TNt{ist, r}(end, 1);
        end
    end
end
self.setAvgResults(QN, UN, RN, TN, AN, WN, CN, XN, runtime, options.method, 0);

if options.verbose
    line_printf('LDES transient analysis complete, timespan = [%g, %g]\n', ...
        options.timespan(1), options.timespan(2));
end
end

% =========================================================================

function FJ = ldesParseForkJoin(data, sn, R)
% FJ = LDESPARSEFORKJOIN(DATA, SN, R)
% Map the engine's "forkJoin" block onto the Fork/Join pairs of sn.fj, ordered
% by fork node and then join node. Empty when the model has no pair or the
% engine wrote no block.
FJ = [];
if ~isfield(sn, 'fj') || isempty(sn.fj) || ~any(sn.fj(:)) || ~isfield(data, 'forkJoin')
    return
end
blk = data.forkJoin;
efork = cellstr(ldesGetField(blk, 'forks', {}));
ejoin = cellstr(ldesGetField(blk, 'joins', {}));
E = numel(efork);
Q = ldesJson2mat(ldesGetField(blk, 'FJQLen', []), E, R);
X = ldesJson2mat(ldesGetField(blk, 'FJRespT', []), E, R);
T = ldesJson2mat(ldesGetField(blk, 'FJTput', []), E, R);
[forks, joins] = find(sn.fj);
fjpairs = sortrows([forks(:), joins(:)]);
P = size(fjpairs, 1);
FJ = struct('forks', fjpairs(:,1)', 'joins', fjpairs(:,2)', ...
    'QLen', zeros(P, R), 'RespT', zeros(P, R), 'Tput', zeros(P, R));
for p = 1:P
    e = find(strcmp(efork, sn.nodenames{fjpairs(p,1)}) & strcmp(ejoin, sn.nodenames{fjpairs(p,2)}), 1);
    if isempty(e) || isempty(X)
        continue
    end
    FJ.QLen(p,:) = Q(e,:);
    FJ.RespT(p,:) = X(e,:);
    FJ.Tput(p,:) = T(e,:);
end
FJ.QLen(~isfinite(FJ.QLen)) = 0;
FJ.RespT(~isfinite(FJ.RespT)) = 0;
FJ.Tput(~isfinite(FJ.Tput)) = 0;
end

function tf = spnChangesTokenCount(sn)
% True when a transition mode fires a different number of tokens of some class
% than it consumes, so that class is not conserved by the net.
tf = false;
for ind = find(sn.nodetype(:)' == NodeType.Transition)
    tp = sn.nodeparam{ind};
    for m = 1:numel(tp.enabling)
        if any(abs(sum(tp.firing{m}, 1) - sum(tp.enabling{m}, 1)) > 0)
            tf = true;
            return;
        end
    end
end
end
