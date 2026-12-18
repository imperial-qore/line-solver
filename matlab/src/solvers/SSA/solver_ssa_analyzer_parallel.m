function [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,snc,StartN,PreemptN]=solver_ssa_analyzer_parallel(sn, init_state, laboptions)
% [XN,UN,QN,RN,TN,CN]=SOLVER_SSA_ANALYZER_PARALLEL(SN, INIT_STATE, LABOPTIONS)
%
% Worker-count-invariant parallel SSA.
%
% The simulation budget is split into a FIXED number of independent
% replications R (laboptions.config.nreplicas). Replication r simulates
% ceil(samples/R) events and is seeded deterministically with (seed+r-1):
% inside a parfor body spmdIndex resolves to 1 in solver_ssa, so the
% effective seed is exactly laboptions.seed+r-1, independent of which
% worker executes the iteration. The R replications are distributed over
% whatever workers the parallel pool provides (and run on the client if no
% pool exists), and the per-replication estimates are averaged.
%
% Because replication r always uses the same seed and sample budget no
% matter how many workers are available, the returned averages depend only
% on (seed, samples, R) and are invariant to the worker count. This is the
% key difference from the previous spmd implementation, whose result varied
% with the pool size (it both divided the budget by, and seeded labs from,
% the runtime number of labs).

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

snc = sn;

% Fixed number of independent replications (worker-count invariant). The
% default lives in SolverOptions ('SSA' case); guard here so the analyzer
% remains usable if called with a hand-built options struct.
if isfield(laboptions,'config') && isfield(laboptions.config,'nreplicas') ...
        && ~isempty(laboptions.config.nreplicas)
    R = max(1, round(laboptions.config.nreplicas));
else
    R = 8;
end

baseSeed = laboptions.seed;
perRepSamples = ceil(laboptions.samples / R);
line_debug('SSA parallel: %d replications x %d events each (requested budget %d, effective %d)', ...
    R, perRepSamples, laboptions.samples, perRepSamples*R);

% per-replication outputs (sliced so they can be populated inside parfor)
XNr = cell(1,R);
UNr = cell(1,R);
QNr = cell(1,R);
RNr = cell(1,R);
TNr = cell(1,R);
CNr = cell(1,R);
StartNr = cell(1,R);
PreemptNr = cell(1,R);
sncr = cell(1,R);

% A parfor worker is a separate MATLAB session that never ran lineStart, so
% its LINE globals (GlobalConstants.Immediate, Zero, the tolerances) are
% empty: State.afterEventCache then assigned [] as an immediate rate and
% raised MATLAB:subsassigndimmismatch. Hand the client's values to every
% replication, which installs them before simulating.
lineGlobals = line_globals_snapshot();

parfor r = 1:R
    repoptions = laboptions;
    repoptions.samples = perRepSamples;
    repoptions.verbose = VerboseLevel.SILENT;
    % Deterministic per-replication seed (see header). solver_ssa adds
    % (lab_idx-1) which is 0 inside parfor, so this seed is used verbatim.
    repoptions.seed = baseSeed + r - 1;
    [XNr{r},UNr{r},QNr{r},RNr{r},TNr{r},CNr{r},sncr{r},StartNr{r},PreemptNr{r}] = ...
        run_replica(snc, init_state, repoptions, lineGlobals);
end

% average the per-replication estimates
QN = cellsum(QNr)/R;
UN = cellsum(UNr)/R;
RN = cellsum(RNr)/R;
TN = cellsum(TNr)/R;
CN = cellsum(CNr)/R;
XN = cellsum(XNr)/R;
% the derived rates average across replications like every other estimate
StartN = cellsum(StartNr)/R;
PreemptN = cellsum(PreemptNr)/R;

% average cache actual hit/miss probabilities across replications
for k=1:snc.nclasses
    for isf=1:sn.nstateful
        ind = sn.statefulToNode(isf); % nodetype is node-indexed, isf is not
        if sn.nodetype(ind) == NodeType.Cache
            sn.nodeparam{ind}.actualhitprob(k) = 0;
            sn.nodeparam{ind}.actualmissprob(k) = 0;
            dlysum = 0;
            for l=1:R
                qntmp = sncr{l};
                if length(qntmp.nodeparam{ind}.hitclass)>=k
                    sn.nodeparam{ind}.actualhitprob(k) = sn.nodeparam{ind}.actualhitprob(k) + (1/R) * qntmp.nodeparam{ind}.actualhitprob(k);
                    sn.nodeparam{ind}.actualmissprob(k) = sn.nodeparam{ind}.actualmissprob(k) + (1/R) * qntmp.nodeparam{ind}.actualmissprob(k);
                    if isfield(qntmp.nodeparam{ind},'actualdelayedhitprob') && numel(qntmp.nodeparam{ind}.actualdelayedhitprob) >= k
                        dlysum = dlysum + (1/R) * qntmp.nodeparam{ind}.actualdelayedhitprob(k);
                    end
                end
            end
            if dlysum > 0
                sn.nodeparam{ind}.actualdelayedhitprob(k) = dlysum;
            end
            % retrieval-system expected latency: the replica average of the
            % serial estimate each replication measured (run_replica)
            if length(sn.nodeparam{ind}.hitclass)>=k
                zsum = 0;
                for l=1:R
                    qntmp = sncr{l};
                    if isfield(qntmp.nodeparam{ind},'actualresidt') && numel(qntmp.nodeparam{ind}.actualresidt) >= k
                        zsum = zsum + (1/R) * qntmp.nodeparam{ind}.actualresidt(k);
                    else
                        zsum = NaN;
                    end
                end
                sn.nodeparam{ind}.actualresidt(k) = zsum;
            end
        end
    end
end
snc = sn;
tranSysState=[];
tranSync=[];
end

function [XN,UN,QN,RN,TN,CN,sncl,StartN,PreemptN]=run_replica(sn, init_state, repoptions, lineGlobals)
% Run a single SSA replication and reduce it to per-station/class averages.
% Kept as a local function so the (parfor-unfriendly) nested indexing runs
% in an ordinary function workspace.

line_globals_install(lineGlobals);

M = sn.nstations;
K = sn.nclasses;
PH = sn.proc;
S = sn.nservers;
NK = sn.njobs';
rates = sn.rates;

% eventCache is not shared across replications
if isfield(repoptions,'config') && isfield(repoptions.config,'eventcache')
    eventCache = EventCache.create(repoptions.config.eventcache, sn);
else
    eventCache = EventCache.create(false, sn);
end

% see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
userCap = sn.cap;
userClasscap = sn.classcap;
[probSysState,SSq,arvRates,depRates,tranSysState,~,sncl,dlyRates,startRates,preemptRates] = solver_ssa(sn, init_state, repoptions, eventCache);

XN = NaN*zeros(1,K);
UN = NaN*zeros(M,K);
QN = NaN*zeros(M,K);
RN = NaN*zeros(M,K);
TN = NaN*zeros(M,K);
CN = NaN*zeros(1,K);
StartN = zeros(M,K);
PreemptN = zeros(M,K);
for k=1:K
    refsf = sncl.stationToStateful(sncl.refstat(k));
    XN(k) = probSysState*depRates(:,refsf,k);
    for ist=1:M
        isf = sncl.stationToStateful(ist);
        TN(ist,k) = probSysState*depRates(:,isf,k);
        QN(ist,k) = probSysState*SSq(:,(ist-1)*K+k);
        StartN(ist,k) = probSysState*startRates(:,isf,k);
        PreemptN(ist,k) = probSysState*preemptRates(:,isf,k);
        switch sncl.sched(ist)
            case SchedStrategy.INF
                UN(ist,k) = QN(ist,k);
            otherwise
                % see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
                if ~isempty(PH{ist}{k})
                    % A LOAD-DEPENDENT STATION IS NORMALIZED BY ITS PEAK
                    % CAPACITY, max(c, max(alpha)), not by the server count: the
                    % scaling multiplies the nominal rate, so dividing by c
                    % alone reports the work delivered against a capacity the
                    % station has already exceeded, and gives a utilization
                    % ABOVE ONE (measured 1.6529 on a closed Delay+Queue, N=4,
                    % alpha = [1 1.5 2 2.5], where the answer is 0.6612). Same
                    % ceff as solver_ssa_analyzer_serial.m and SolverCTMC.
                    ceff = S(ist);
                    if ~isempty(sncl.lldscaling) && ist <= size(sncl.lldscaling,1)
                        ceff = max(ceff, max(sncl.lldscaling(ist,:)));
                    end
                    % see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
                    % a RENEGING class abandons without completing: carried load only
                    isReneg = isfield(sncl,'impatienceClass') && ist <= size(sncl.impatienceClass,1) ...
                        && k <= size(sncl.impatienceClass,2) && sncl.impatienceClass(ist,k) == ImpatienceType.RENEGING;
                    if (isinf(sncl.njobs(k)) && (isfinite(userCap(ist)) || isfinite(userClasscap(ist,k)))) || isReneg
                        UN(ist,k) = TN(ist,k)/rates(ist,k)/ceff;
                    else
                        % arvRates columns are STATEFUL nodes, as in the serial analyzer:
                        % the station index read the wrong node behind a non-station one (a Cache)
                        UN(ist,k) = probSysState*arvRates(:,isf,k)/rates(ist,k)/ceff;
                    end
                end
        end
    end
end

% True BAS (BUG-110): a completed job held by a blocking station counts at its
% destination, not where it is held, as in SolverCTMC; at an INF station the
% held job also stops counting as busy (UN = QN there).
[QNbasOut, QNbasIn] = ssa_bas_held(sncl, tranSysState);
QN = QN - QNbasOut + QNbasIn;
isInfSt = (sncl.sched(:) == SchedStrategy.INF);
UN(isInfSt,:) = UN(isInfSt,:) - QNbasOut(isInfSt,:);

% servers held for a pending REPLY: in QLen and Util, not in RespT (see the serial analyzer)
QNheld = ssa_reply_held(sncl, tranSysState);
QN = QN + QNheld;
UN = UN + QNheld ./ repmat(S(:), 1, K);

for k=1:K
    for ist=1:M
        if TN(ist,k)>0
            RN(ist,k) = (QN(ist,k)-QNheld(ist,k))./TN(ist,k);
        else
            RN(ist,k) = 0;
        end
    end
    CN(k) = NK(k)./XN(k);
end

QN(isnan(QN))=0;
CN(isnan(CN))=0;
RN(isnan(RN))=0;
UN(isnan(UN))=0;
XN(isnan(XN))=0;
TN(isnan(TN))=0;

% update cache actual hit and miss data for this replication
TNcache = zeros(sncl.nstateful,K);
DNcache = zeros(sncl.nstateful,K);
for k=1:K
    for isf=1:sncl.nstateful
        if sncl.nodetype(sncl.statefulToNode(isf)) == NodeType.Cache
            TNcache(isf,k) = probSysState*depRates(:,isf,k);
            if ~isempty(dlyRates)
                DNcache(isf,k) = probSysState*dlyRates(:,isf,k);
            end
        end
    end
end
% same accounting as solver_ssa_analyzer_serial (see _kb/09-ldes-and-cache.md):
% the hit-class departures already contain the released delayed hits, which
% are carved out rather than counted as hits
for k=1:K
    for isf=1:sncl.nstateful
        ind = sncl.statefulToNode(isf);
        if sncl.nodetype(ind) == NodeType.Cache
            if length(sncl.nodeparam{ind}.hitclass)>=k
                h = sncl.nodeparam{ind}.hitclass(k);
                m = sncl.nodeparam{ind}.missclass(k);
                if h>0 && m>0
                    tot = sum(TNcache(isf,[h,m]));
                    dly = DNcache(isf,k);
                    sncl.nodeparam{ind}.actualhitprob(k) = max(TNcache(isf,h)-dly,0)/tot;
                    sncl.nodeparam{ind}.actualmissprob(k) = TNcache(isf,m)/tot;
                    if dly > 0
                        sncl.nodeparam{ind}.actualdelayedhitprob(k) = dly/tot;
                    end
                else
                    sncl.nodeparam{ind}.actualhitprob(k) = NaN;
                    sncl.nodeparam{ind}.actualmissprob(k) = NaN;
                end
                sncl.nodeparam{ind}.actualresidt(k) = replica_retrieval_latency(sncl, ind, isf, k, h, m, QN, TNcache, tranSysState);
            end
        end
    end
end
end

function expectedLatency = replica_retrieval_latency(sn, ind, isf, k, h, m, QN, TNcache, tranSysState)
% Retrieval-system expected latency of read class K at cache node IND over one
% replication, the estimator of solver_ssa_analyzer_serial (eq. latency tot):
%
%   Z_k = (inflight_k + d_k) / (hit_k + miss_k departure rate at the cache)
%
% inflight_k is the population of the retrieval classes of K (QN), d_k the
% time average of block B (the requests merged onto an in-flight fetch) over
% the recorded path, and the denominator the hit-class plus miss-class
% departure rate, which already holds the released delayed hits. NaN for a
% class without a retrieval system or a cache that receives no reads.
expectedLatency = NaN;
np = sn.nodeparam{ind};
if ~(isfield(np, 'retrievalSystemQueueIndices') ...
        && isKey(np.retrievalSystemQueueIndices, int32(k-1)) ...
        && ~isempty(np.retrievalSystemQueueIndices{int32(k-1)}))
    return
end
[~, ~, rcOrigClass] = State.cacheRetrievalClassMap(sn, ind);
dk = 0;
if ~isempty(rcOrigClass) && iscell(tranSysState) ...
        && numel(tranSysState) >= 1+isf && ~isempty(tranSysState{1})
    cumt = tranSysState{1}(:);
    dt = [cumt(1); diff(cumt)];
    Ttot = sum(dt);
    X = tranSysState{1+isf};
    nrc = numel(rcOrigClass);
    if Ttot > 0 && size(X,2) >= nrc
        bmean = (dt' * X(:,(size(X,2)-nrc+1):size(X,2))) / Ttot;
        dk = sum(bmean(rcOrigClass == k));
    end
end
inflightk = 0;
if isfield(np,'retrievalClasses') && size(np.retrievalClasses,2) >= k
    for i = 1:size(np.retrievalClasses,1)
        r = np.retrievalClasses(i,k);
        if r > 0 && r <= size(QN,2)
            qr = QN(:,r);
            inflightk = inflightk + sum(qr(~isnan(qr)));
        end
    end
end
readRate = 0;
if h > 0
    readRate = readRate + TNcache(isf,h);
end
if m > 0
    readRate = readRate + TNcache(isf,m);
end
if readRate > GlobalConstants.Zero
    expectedLatency = (inflightk + dk) / readRate;
end
end

function g = line_globals_snapshot()
% The client's LINE globals, as lineStart set them.
global LINEStdOut LINEVerbose LINEVersion LINEDoChecks LINEDummyMode
global LINECoarseTol LINEFineTol LINEImmediate LINEZero LINEMaxInt
global BuToolsVerbose BuToolsCheckInput BuToolsCheckPrecision
g = struct('LINEStdOut', LINEStdOut, 'LINEVerbose', LINEVerbose, ...
    'LINEVersion', LINEVersion, 'LINEDoChecks', LINEDoChecks, ...
    'LINEDummyMode', LINEDummyMode, 'LINECoarseTol', LINECoarseTol, ...
    'LINEFineTol', LINEFineTol, 'LINEImmediate', LINEImmediate, ...
    'LINEZero', LINEZero, 'LINEMaxInt', LINEMaxInt, ...
    'BuToolsVerbose', BuToolsVerbose, 'BuToolsCheckInput', BuToolsCheckInput, ...
    'BuToolsCheckPrecision', BuToolsCheckPrecision);
end

function line_globals_install(g)
% Install the client's LINE globals in this (possibly worker) session.
global LINEStdOut LINEVerbose LINEVersion LINEDoChecks LINEDummyMode
global LINECoarseTol LINEFineTol LINEImmediate LINEZero LINEMaxInt
global BuToolsVerbose BuToolsCheckInput BuToolsCheckPrecision
LINEStdOut = g.LINEStdOut; LINEVerbose = g.LINEVerbose;
LINEVersion = g.LINEVersion; LINEDoChecks = g.LINEDoChecks;
LINEDummyMode = g.LINEDummyMode; LINECoarseTol = g.LINECoarseTol;
LINEFineTol = g.LINEFineTol; LINEImmediate = g.LINEImmediate;
LINEZero = g.LINEZero; LINEMaxInt = g.LINEMaxInt;
BuToolsVerbose = g.BuToolsVerbose; BuToolsCheckInput = g.BuToolsCheckInput;
BuToolsCheckPrecision = g.BuToolsCheckPrecision;
end
