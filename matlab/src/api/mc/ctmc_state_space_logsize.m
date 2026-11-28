function logNstates = ctmc_state_space_logsize(sn, options)
% LOGNSTATES = CTMC_STATE_SPACE_LOGSIZE(SN, OPTIONS)
%
% Worst-case log-size of the CTMC state space induced by SN. The estimate is
% the product of six factors, summed in log space:
%
%   1. job placements: stars-and-bars C(n_k+M-1,M-1) per class, over the
%      stations that do NOT keep an ordered buffer, with open classes
%      holding AT MOST cutoff jobs over the non-Source stations, and a closed
%      chain whose jobs switch class counted as ONE population unit over its
%      (station, class) pairs;
%   2. buffer orderings: a station outside the share family keeps the CLASS
%      SEQUENCE of the jobs it holds, so with K>1 classes each occupancy
%      vector is as many states as its sequences. Bounded by the number of
%      sequences of length at most sum(n_k) over K symbols, once per such
%      station;
%   3. service phases: sn.phasessz raised to the number of jobs that can be
%      in service concurrently at each station;
%   4. routing state: one pointer over the outgoing links per (node,class)
%      using RROBIN or WRROBIN;
%   5. cache content: the ordered items held by each Cache node; its in-transit
%      job slot is summed with the placements, taking a closed job out of its chain;
%   6. fork-join tags: the sibling groups in progress at the branch stations of
%      an open or quorum fork-join section (ctmc_fj_tag_logsize).
%
% This is the quantity fed to CTMC_MEMORY_GATE. It is exposed separately so
% that SolverAUTO can screen CTMC out of a candidate ranking without building
% the chain; see SolverCTMC.isStateSpaceTractable.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(options)
    options = SolverCTMC.defaultOptions();
end

M = sn.nstations;
K = sn.nclasses;
NK = sn.njobs;

cutoff = options.cutoff;
if isempty(cutoff) || all(isinf(cutoff(:)))
    % Same default the CTMC analyzer installs for open/mixed models.
    cutoff = ceil(6000^(1/(M*K)));
else
    cutoff = max(cutoff(isfinite(cutoff)));
end

shareSched = [SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.DPS, ...
    SchedStrategy.GPS, SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, ...
    SchedStrategy.GPSPRIO, SchedStrategy.LPS];

% ORDERED BUFFERS, computed EXACTLY and with POPULATION CONSERVED across them.
% A station outside the share family keeps the class SEQUENCE of the jobs it
% holds. Three things this gets right that a bound did not:
%  - placement and ordering are counted TOGETHER, so they cannot double count;
%  - a job placed at one ordered station is NOT available to another (charging
%    each station the full population priced a 2-station PAS model at
%    1957*1957 = 3829849 against a true 5040);
%  - CUTOFF TRUNCATES AN OPEN CLASS'S POPULATION IN THE NETWORK, exactly as the
%    plain stars-and-bars term has always treated it, so open classes are
%    conserved too. Treating them as per-station independent priced
%    prio_hol_open (3 ordered stations, cutoff 1) at 32768 and refused a model
%    that solves in a fraction of a second.
% A finite station capacity bounds the buffer TOTAL, sum_k m_k <= cap, not each
% class separately; per-class bounds come from sn.classcap.
if isfield(sn,'issignal') && ~isempty(sn.issignal)
    buffered = find(~logical(sn.issignal(:)'));
else
    buffered = 1:K;
end
% PREEMPT FAMILY. A preempt-family station stores the phase of EVERY job it
% holds, the buffered ones as [class, phase] pairs (State.fromMarginal), so a
% class-k job there is phasessz(i,k) states on its own. Pricing only the jobs
% in service let a FCFSPRPRIO queue with an Erlang-2 class be read as 6862
% states at cutoff 6 against 148863 enumerated, and cutoff 8 then ran past
% 10 GB unrefused. Such a station enters the ordered DP even with a single
% buffered class, carrying the per-job phase weight there.
preemptSched = [SchedStrategy.LCFSPR, SchedStrategy.LCFSPRPRIO, SchedStrategy.LCFSPI, ...
    SchedStrategy.LCFSPIPRIO, SchedStrategy.FCFSPR, SchedStrategy.FCFSPRPRIO, ...
    SchedStrategy.FCFSPI, SchedStrategy.FCFSPIPRIO, SchedStrategy.RR];
isPreempt = false(1, M);
for i = 1:M
    isPreempt(i) = any(sn.sched(i) == preemptSched);
end
hasPh = isfield(sn,'phasessz') && ~isempty(sn.phasessz);
logPh = zeros(M, K);
if hasPh
    for i = 1:min(M, size(sn.phasessz,1))
        for k = 1:min(K, size(sn.phasessz,2))
            p = sn.phasessz(i,k);
            if isfinite(p) && p > 1
                logPh(i,k) = log(p);
            end
        end
    end
end
ordIdx = [];
for i = 1:M
    if isPreempt(i) || (numel(buffered) > 1 && sn.sched(i) ~= SchedStrategy.EXT ...
            && ~any(sn.sched(i) == shareSched))
        ordIdx(end+1) = i; %#ok<AGROW>
    end
end
nOrd = numel(ordIdx);

logNstates = 0;
nkEff = zeros(1,K);
for k = 1:K
    if isinf(NK(k)), nkEff(k) = cutoff; else, nkEff(k) = NK(k); end
end

% A ZERO per-class capacity means the class is DISABLED at that station, so it
% never occupies a slot there and the placement term must spread it over the
% stations that admit it, not over all M. ld_whittle_bandwidth disables each of
% its three PS routes for the other two classes; counting all M=4 priced it at
% nchoosek(9,6)^3 = 592704 states, 7852 GB under the quadratic byte model, and
% the gate refused a model whose true space is 7^3 = 343. The ordered branch
% below already reads classcap through capsPer; only the placement terms were
% blind to it.
%
% ZERO VISITS IS THE SECOND WAY IN, see CTMC_NEVER_OCCUPIES below.
hasCcap = isfield(sn,'classcap') && ~isempty(sn.classcap);
never = ctmc_never_occupies(sn, M, K);
admits = @(i, k) ~(hasCcap && i <= size(sn.classcap,1) ...
    && k <= size(sn.classcap,2) && sn.classcap(i,k) == 0) && ~never(i,k);
admitting = @(k, stations) nnz(arrayfun(@(i) admits(i,k), stations));

% A class no station admits holds no job anywhere, so its population is zero
% rather than the cutoff. Leaving it at the cutoff made the class occupy ordered
% buffers it can never enter: test_classswitch_ctmc is a Source -> FCFS Queue ->
% Sink model whose second open class exists only as the switch target on the
% queue's departure arc, and pricing it as cutoff many jobs of BOTH classes in
% the FCFS buffer read 184755 states against the 11 the generator enumerates,
% predicted 17.62 GB, and had the gate refuse a model that solves in 0.05 s.
for k = 1:K
    if nkEff(k) > 0 && admitting(k, 1:M) == 0
        nkEff(k) = 0;
    end
end

% AN OPEN CLASS HOLDS AT MOST nkEff JOBS, not exactly nkEff: the generator
% enumerates 0..cutoff of them. The Source counts as an admitting station and
% plays the slack bin, C(n+M'-1+1-1, M') = C(n+M', M') over the M' non-Source
% stations, but only for a class the Source itself emits. A class that exists
% only as a switch target downstream (a cache's hit and miss classes) has zero
% visits at the Source, lost the slack bin and was priced at ONE placement:
% an open LRU cache feeding a Delay and a PS queue read 24 states against 11616.
isExtSt = false(1, M);
for i = 1:M
    isExtSt(i) = sn.sched(i) == SchedStrategy.EXT;
end

% CLOSED CHAINS THAT SWITCH CLASS. Their population is conserved per CHAIN, not
% per class: LINE gives the reference class all N jobs and the switch targets
% none, so per-class terms placed N jobs over the reference class's stations and
% NONE over the targets'. A closed cache loop (Delay -> Cache -> Delay, hit/miss
% classes back) read 2880 states against 4320, a closed class-switching tandem
% 4 against 10. Such a chain is ONE population unit: its N jobs spread over every
% (station, class) pair it can occupy, C(N+P-1, P-1), and at an ordered station
% the DP sums over the chain's class mixes there. Each class of the chain may hold
% up to N jobs, which also bounds its phase and capacity terms. Same rule as
% python memory_guard.state_space_log_size.
nkAdmit = false(1, K);
for k = 1:K
    nkAdmit(k) = admitting(k, 1:M) > 0;
end
unitOf = zeros(1, K);
unitCls = {};
if isfield(sn,'chains') && ~isempty(sn.chains)
    for c = 1:size(sn.chains,1)
        cls = find(logical(sn.chains(c,1:min(K,size(sn.chains,2)))) & isfinite(NK(1:min(K,size(sn.chains,2)))) ...
            & nkAdmit(1:min(K,size(sn.chains,2))));
        if numel(cls) > 1
            nkEff(cls) = sum(NK(cls));
            unitCls{end+1} = cls; %#ok<AGROW>
            unitOf(cls) = numel(unitCls);
        end
    end
end
for k = 1:K
    if unitOf(k) == 0
        unitCls{end+1} = k; %#ok<AGROW>
        unitOf(k) = numel(unitCls);
    end
end

X = struct();
X.sn = sn; X.M = M; X.K = K; X.NK = NK; X.buffered = buffered; X.ordIdx = ordIdx;
X.isPreempt = isPreempt; X.logPh = logPh; X.isExtSt = isExtSt;
X.admits = admits; X.admitting = admitting; X.unitOf = unitOf; X.unitCls = unitCls;

% A CACHE'S IN-TRANSIT SLOT holds no job or one job of any class visiting the
% cache. A closed job held there is NOT at a station, so it is taken out of its
% chain's population; multiplying the placements by (1 + nin) counted that job
% twice and read the closed cache loop at 2x truth. An open job's truncated
% population is not reduced, as the generator enumerates it.
transit = ctmc_cache_transit_classes(sn, K);
combos = 1;
for t = 1:numel(transit)
    combos = combos * (1 + numel(unique(unitOf(transit{t}))));
end
if isempty(transit) || combos > 4096
    logNstates = logNstates + ctmc_placement_block(nkEff, X);
    for t = 1:numel(transit)
        logNstates = logNstates + log(1 + numel(transit{t}));
    end
else
    opts = cell(1, numel(transit));
    for t = 1:numel(transit)
        us = unique(unitOf(transit{t}));
        o = [0, 1];                                   % [unit, weight]; unit 0 = empty slot
        for u = us
            o(end+1,:) = [u, nnz(unitOf(transit{t}) == u)]; %#ok<AGROW>
        end
        opts{t} = o;
    end
    nopt = cellfun(@(o) size(o,1), opts);
    vals = [];
    for pidx = 1:prod(nopt)
        sub = cell(1, numel(nopt));
        [sub{:}] = ind2sub([nopt, 1], pidx);
        nk = nkEff; lw = 0; ok = true;
        for t = 1:numel(nopt)
            u = opts{t}(sub{t},1);
            if u == 0, continue; end
            lw = lw + log(opts{t}(sub{t},2));
            cls = unitCls{u};
            if isfinite(NK(cls(1)))
                nk(cls) = nk(cls) - 1;
                if nk(cls(1)) < 0, ok = false; end
            end
        end
        if ok
            vals(end+1) = lw + ctmc_placement_block(nk, X); %#ok<AGROW>
        end
    end
    top = max(vals);
    logNstates = logNstates + top + log(sum(exp(vals - top)));
end

if isfield(sn,'phasessz') && ~isempty(sn.phasessz)
    for i = 1:min(M, size(sn.phasessz,1))
        if isPreempt(i)
            continue % every job's phase is already in the ordered term
        end
        for k = 1:min(K, size(sn.phasessz,2))
            p = sn.phasessz(i,k);
            if ~isfinite(p) || p <= 1 || ~admits(i, k)
                continue % a pair the class never occupies has no phase to keep
            end
            if sn.sched(i) == SchedStrategy.EXT
                m = 1;
            elseif any(sn.sched(i) == shareSched)
                m = nkEff(k);
            else
                m = min(nkEff(k), sn.nservers(i));
            end
            if ~isfinite(m)
                m = nkEff(k);
            end
            logNstates = logNstates + gammaln(1+m+p-1) - gammaln(1+p-1) - gammaln(1+m);
        end
    end
end

if isfield(sn,'routing') && ~isempty(sn.routing) && isfield(sn,'connmatrix') && ~isempty(sn.connmatrix)
    for ind = 1:min(size(sn.routing,1), size(sn.connmatrix,1))
        nout = nnz(sn.connmatrix(ind,:));
        if nout <= 1
            continue
        end
        nrr = sum(sn.routing(ind,:) == RoutingStrategy.RROBIN | ...
                  sn.routing(ind,:) == RoutingStrategy.WRROBIN);
        if nrr > 0
            logNstates = logNstates + nrr * log(nout);
        end
    end
end

% 5. cache content: a Cache node keeps the ORDERED placement of C = sum(itemcap)
%    distinct items out of n (State.spaceCache), n!/(n-C)! local states, times
%    the subsets of at most rsCap of the other n-C items in its retrieval system.
%    Leaving it out priced an open LRU cache (10 items, capacity 3) as if it had
%    one local state and let a chain 720 times larger run unannounced.
if isfield(sn,'nodetype') && isfield(sn,'nodeparam') && ~isempty(sn.nodeparam)
    for ind = find(sn.nodetype(:)' == NodeType.Cache)
        if ind > numel(sn.nodeparam) || ~isstruct(sn.nodeparam{ind}) || ~isfield(sn.nodeparam{ind},'nitems')
            continue
        end
        n = sn.nodeparam{ind}.nitems;
        C = min(sum(sn.nodeparam{ind}.itemcap), n);
        logNstates = logNstates + gammaln(n+1) - gammaln(n-C+1);
        % the job in transit is priced with the placements, see CTMC_CACHE_TRANSIT_CLASSES
        if isfield(sn.nodeparam{ind},'retrievalSystemCapacity') && sn.nodeparam{ind}.retrievalSystemCapacity > 0
            rest = n - C;
            s = 0:min(sn.nodeparam{ind}.retrievalSystemCapacity, rest);
            lt = gammaln(rest+1) - gammaln(s+1) - gammaln(rest-s+1);
            top = max(lt);
            logNstates = logNstates + top + log(sum(exp(lt - top)));
        end
    end
end

% 6. fork-join tags: SolverCTMC solves a fork-join model on its tag-augmented
%    struct (ModelAdapter.fjtag), whose sibling classes are absent from SN.
%    For an open chain through a Fork, or a quorum join, the tag pool is a
%    truncation and the sibling groups in progress multiply the space; leaving
%    them out let SolverAUTO pick CTMC for an open fork-join model that then
%    ran for most of an hour at the default cutoff.
logNstates = logNstates + ctmc_fj_tag_logsize(sn, cutoff, shareSched);
end

function lt = ctmc_fj_tag_logsize(sn, cutoff, shareSched)
% Log of the tag configurations of the truncated fork-join sections of SN.
% For every Fork whose class-r chain is open, or whose Join is a quorum
% (sn_join_quorum < branches), T = max(cutoff, N): each class-r branch station
% found by a walk from the fork heads up to the join over sn.rtnodes adds
% T*log(2) at a sharing station (a subset of the tags present) or
% log(sum_{k=0..T} T!/(T-k)!) at an ordered one (sequences of distinct tags).
% Twin of _fj_tag_log_size in the Python memory_guard.
lt = 0;
if ~isfield(sn,'fj') || isempty(sn.fj) || ~any(sn.fj(:)) || ~isfinite(cutoff) ...
        || ~isfield(sn,'rtnodes') || isempty(sn.rtnodes)
    return
end
K = sn.nclasses;
rtn = sn.rtnodes;
for f = find(any(sn.fj, 2))'
    j = find(sn.fj(f,:), 1);
    for r = 1:K
        cols = find(rtn((f-1)*K+r, :) > 0);
        cols = cols(mod(cols-1, K)+1 == r);
        heads = floor((cols-1)/K) + 1;
        if numel(heads) < 2
            continue
        end
        quorum = sn_join_quorum(sn, j, r, numel(heads)) < numel(heads);
        if isfinite(sn.njobs(r)) && ~quorum
            continue
        end
        N = 0;
        if isfinite(sn.njobs(r))
            N = sn.njobs(r);
        end
        T = floor(max(cutoff, N));
        seen = [];
        frontier = heads;
        while ~isempty(frontier)
            n = frontier(end); frontier(end) = [];
            if any(seen == n) || n == j
                continue
            end
            seen(end+1) = n; %#ok<AGROW>
            nc = find(rtn((n-1)*K+r, :) > 0);
            nc = nc(mod(nc-1, K)+1 == r);
            frontier = [frontier, floor((nc-1)/K) + 1]; %#ok<AGROW>
        end
        for n = seen
            if ~sn.isstation(n)
                continue
            end
            ist = sn.nodeToStation(n);
            if any(sn.sched(ist) == shareSched)
                lt = lt + T * log(2);
            else
                k = 0:T;
                v = gammaln(T+1) - gammaln(T-k+1);
                top = max(v);
                lt = lt + top + log(sum(exp(v - top)));
            end
        end
    end
end
end

function lt = ctmc_placement_term(n, isOpen, Mopen, Mall)
% Log stars-and-bars placements of one class: AT MOST n open jobs over the Mopen
% non-Source stations admitting it, or EXACTLY n closed jobs over max(Mall,1).
if isOpen
    lt = gammaln(1+n+Mopen) - gammaln(1+Mopen) - gammaln(1+n);
else
    Mk = max(Mall, 1);
    lt = gammaln(1+n+Mk-1) - gammaln(1+Mk-1) - gammaln(1+n);
end
end

function lp = ctmc_placement_block(nk, X)
% Log count of the job placements (and buffer orderings) with per-class
% populations NK; X carries the model-level context of the caller.
sn = X.sn; M = X.M; K = X.K; NK = X.NK; buffered = X.buffered; ordIdx = X.ordIdx;
admits = X.admits; admitting = X.admitting; unitOf = X.unitOf; unitCls = X.unitCls;
nOrd = numel(ordIdx);
nonExt = find(~X.isExtSt);
lp = 0;
if nOrd == 0
    for u = 1:numel(unitCls)
        lp = lp + ctmc_unit_placement(u, 1:M, nk, X, nonExt);
    end
    return
end
remIdx = setdiff(1:M, ordIdx);
for k = setdiff(1:K, buffered)
    lp = lp + ctmc_placement_term(nk(k), isinf(NK(k)), admitting(k, nonExt), admitting(k, 1:M));
end
njb = floor(nk(buffered));
% population units of the buffered classes; each spreads its leftovers over the
% share (station, class) pairs it can occupy, a switching chain over all its classes'
bunits = unique(unitOf(buffered), 'stable');
bUnitOf = arrayfun(@(k) find(bunits == unitOf(k), 1), buffered);
njU = arrayfun(@(u) floor(nk(unitCls{u}(1))), bunits);
mRemU = arrayfun(@(u) sum(arrayfun(@(k) admitting(k, remIdx), unitCls{u})), bunits);
capsPer = zeros(nOrd, numel(njb));
capTot = inf(1, nOrd);
for a = 1:nOrd
    i = ordIdx(a);
    for bi = 1:numel(buffered)
        c = njb(bi);
        if isfield(sn,'classcap') && ~isempty(sn.classcap) && i <= size(sn.classcap,1) ...
                && buffered(bi) <= size(sn.classcap,2) && isfinite(sn.classcap(i,buffered(bi)))
            c = min(c, floor(sn.classcap(i,buffered(bi))));
        end
        if ~admits(i, buffered(bi))
            c = 0;
        end
        capsPer(a,bi) = c;
    end
    if isfield(sn,'cap') && ~isempty(sn.cap) && i <= numel(sn.cap) && isfinite(sn.cap(i))
        capTot(a) = floor(sn.cap(i));
    end
end
if prod(njU+1) <= 1e6
    logPhPer = zeros(nOrd, numel(njb));
    for a = 1:nOrd
        if X.isPreempt(ordIdx(a))
            logPhPer(a,:) = X.logPh(ordIdx(a), buffered);
        end
    end
    % An LCFSPRIO station keeps only the order WITHIN a priority level
    % (State.priorityCanonicalBuffers), so its ordering count is a per-level
    % multinomial; NaN marks a station that orders all its jobs.
    levPer = nan(nOrd, numel(njb));
    for a = 1:nOrd
        if sn.sched(ordIdx(a)) == SchedStrategy.LCFSPRIO && isfield(sn,'classprio') && ~isempty(sn.classprio)
            levPer(a,:) = sn.classprio(buffered);
        end
    end
    lp = lp + ctmc_logOrderedJoint(capsPer, capTot, njU, bUnitOf, mRemU, logPhPer, levPer);
else
    Kb = numel(njb); T = sum(njb);
    if Kb > 1 % one class has a single sequence; only a preempt station gets here with it
        logKb = log(Kb);
        lp = lp + nOrd * ((T+1)*logKb - log(Kb-1) + log1p(-exp(-(T+1)*logKb)));
    end
    for k = buffered
        Mk = admitting(k, remIdx);
        if Mk >= 1
            lp = lp + gammaln(1+nk(k)+Mk-1) - gammaln(1+Mk-1) - gammaln(1+nk(k));
        end
    end
    for i = find(X.isPreempt)
        lp = lp + sum(nk(buffered) .* X.logPh(i, buffered));
    end
end
end

function lt = ctmc_unit_placement(u, stations, nk, X, nonExt)
% Log placements of population unit U: one class as CTMC_PLACEMENT_TERM, or a
% switching closed chain's N jobs over its P admitted (station, class) pairs.
cls = X.unitCls{u};
if numel(cls) == 1
    k = cls;
    lt = ctmc_placement_term(nk(k), isinf(X.NK(k)), X.admitting(k, nonExt), X.admitting(k, 1:X.M));
    return
end
n = nk(cls(1));
P = 0;
for k = cls
    P = P + X.admitting(k, stations);
end
P = max(P, 1);
lt = gammaln(n+P) - gammaln(P) - gammaln(n+1);
end

function transit = ctmc_cache_transit_classes(sn, K)
% Per Cache node with an item count, the classes that visit it, i.e. the classes
% its in-transit job slot can hold (State.spaceCache).
transit = {};
if ~isfield(sn,'nodetype') || ~isfield(sn,'nodeparam') || isempty(sn.nodeparam)
    return
end
for ind = find(sn.nodetype(:)' == NodeType.Cache)
    if ind > numel(sn.nodeparam) || ~isstruct(sn.nodeparam{ind}) || ~isfield(sn.nodeparam{ind},'nitems')
        continue
    end
    cls = [];
    if isfield(sn,'visits') && ~isempty(sn.visits) && isfield(sn,'nodeToStateful')
        isf = sn.nodeToStateful(ind);
        for k = 1:K
            c = find(sn.chains(:,k), 1);
            if ~isempty(c) && c <= numel(sn.visits) && ~isempty(sn.visits{c}) ...
                    && isf <= size(sn.visits{c},1) && sn.visits{c}(isf,k) > 1e-12
                cls(end+1) = k; %#ok<AGROW>
            end
        end
    end
    transit{end+1} = cls; %#ok<AGROW>
end
end

function never = ctmc_never_occupies(sn, M, K)
% NEVER = CTMC_NEVER_OCCUPIES(SN, M, K)
%
% (M,K) logical: station I provably never holds a class-K job.
%
% THE STATE SPACE GENERATOR ALREADY KNOWS THIS, and this file claims to bound
% what the generator enumerates, so it has to read the same field.
% State.spaceGeneratorNodes sets capacityc(ind,r) = 0 whenever the chain visit
% ratio sn.visits{c}(isf,r) is zero, because a class the routing never delivers
% to a station cannot be there. Only an SPN PLACE escapes, keeping its declared
% initial marking (State.initialOccupancy), so a Place is left alone here too.
%
% Reading only sn.classcap missed all of it: refreshCapacity zeroes a
% (station,class) pair when its SERVICE RATE is NaN, which says the class is
% disabled at the station, not that nothing routes to it as that class. A class
% that exists only as a switch target on some departure arc has a perfectly good
% service rate everywhere and a visit ratio of zero everywhere.
%
% VISIT ROWS ARE STATEFUL-NODE INDEXED, not station indexed (see
% sn_refresh_visits), so the station index is mapped through stationToStateful
% first. Anything this cannot resolve -- no visits, no mapping, no chain for the
% class -- leaves the pair admitted, which keeps the estimate an upper bound.

% A pair the chain never enters carries floating-point noise (~1e-17) rather
% than an exact 0; ctmc_ssg uses the same tolerance for the same reason.
VISIT_ZERO_TOL = 1e-12;

never = false(M, K);
if ~isfield(sn,'visits') || isempty(sn.visits) || ~isfield(sn,'chains') || isempty(sn.chains)
    return
end
if ~isfield(sn,'stationToStateful') || numel(sn.stationToStateful) < M
    return
end
hasNodeType = isfield(sn,'nodetype') && ~isempty(sn.nodetype) ...
    && isfield(sn,'stationToNode') && ~isempty(sn.stationToNode);
for i = 1:M
    if hasNodeType && i <= numel(sn.stationToNode)
        nd = sn.stationToNode(i);
        if nd >= 1 && nd <= numel(sn.nodetype) && sn.nodetype(nd) == NodeType.Place
            continue
        end
    end
    isf = sn.stationToStateful(i);
    for k = 1:K
        c = find(sn.chains(:,k), 1);
        if isempty(c) || c > numel(sn.visits) || isempty(sn.visits{c})
            continue
        end
        V = sn.visits{c};
        if isf < 1 || isf > size(V,1) || k > size(V,2)
            continue
        end
        v = V(isf,k);
        if isfinite(v) && abs(v) < VISIT_ZERO_TOL
            never(i,k) = true;
        end
    end
end
end

% ------------------------------------------------------------------------
function lv = ctmc_logOrderedJoint(capsPer, capTot, njU, bUnitOf, mRemU, logPhPer, levPer)
% Log count of (placement, ordering) configurations over ALL order-preserving
% stations at once, population conserved. State is the per-class jobs still to
% place, held in a linear array over the box 0..njb (no containers.Map).
% levPer(a,:) gives the priority level of each buffered class at a station that
% orders jobs only within a level (LCFSPRIO), NaN where every job is ordered.
% The state is indexed by POPULATION UNIT (njU), the stations by class:
% bUnitOf(k) is the unit of buffered class k, and unit u spreads what is left
% after the ordered stations over mRemU(u) share (station, class) slots.
Kb = numel(bUnitOf);
U = numel(njU);
dims = njU + 1;
nstate = prod(dims);
L = -inf(1, nstate);
L(idxOf(njU, dims)) = 0;              % start: everything still to place
for a = 1:size(capsPer,1)
    Lnew = -inf(1, nstate);
    caps = capsPer(a,:); ct = capTot(a); lph = logPhPer(a,:);
    lev = levPer(a,:);
    if all(isnan(lev)), ulev = []; else, ulev = unique(lev); end
    for si = 1:nstate
        if ~isfinite(L(si)), continue; end
        rem = subOf(si, dims);
        av = min(caps, rem(bUnitOf));
        mgrid = cell(1,Kb);
        for k = 1:Kb, mgrid{k} = 0:av(k); end
        [gg{1:Kb}] = ndgrid(mgrid{:});
        for gi = 1:numel(gg{1})
            m = zeros(1,Kb);
            for k = 1:Kb, m(k) = gg{k}(gi); end
            t = sum(m);
            if isfinite(ct) && t > ct, continue; end
            if isempty(ulev)
                v = L(si) + gammaln(t+1) - sum(gammaln(m+1)) + sum(m .* lph);
            elseif t == 0
                v = L(si);
            else
                % the job in service may be of any class present (a
                % non-preemptive server holds any class), the rest are
                % ordered within their level only: sum over the class c in
                % service of the per-level multinomials of m - e_c, as the
                % full-sequence count above is exact for one server
                lc = -inf(1, Kb);
                for c = find(m > 0)
                    mc = m; mc(c) = mc(c) - 1;
                    lc(c) = -sum(gammaln(mc+1));
                    for l = ulev
                        lc(c) = lc(c) + gammaln(sum(mc(lev == l))+1);
                    end
                end
                top = max(lc);
                v = L(si) + top + log(sum(exp(lc - top))) + sum(m .* lph);
            end
            used = accumarray(bUnitOf(:), m(:), [U 1])';
            if any(used > rem), continue; end
            di = idxOf(rem - used, dims);
            if isfinite(Lnew(di))
                mx = max(Lnew(di), v);
                Lnew(di) = mx + log(exp(Lnew(di)-mx) + exp(v-mx));
            else
                Lnew(di) = v;
            end
        end
    end
    L = Lnew;
end
terms = [];
for si = 1:nstate
    if ~isfinite(L(si)), continue; end
    rem = subOf(si, dims);
    v = L(si);
    if any(rem(mRemU < 1) > 0)
        continue
    end
    w = mRemU >= 1;
    v = v + sum(gammaln(rem(w)+mRemU(w)) - gammaln(rem(w)+1) - gammaln(mRemU(w)));
    terms(end+1) = v; %#ok<AGROW>
end
if isempty(terms), lv = -inf; return; end
top = max(terms);
lv = top + log(sum(exp(terms - top)));
end

function ix = idxOf(v, dims)
ix = 1; mult = 1;
for k = 1:numel(dims)
    ix = ix + v(k)*mult;
    mult = mult * dims(k);
end
end

function v = subOf(ix, dims)
v = zeros(1, numel(dims)); r = ix - 1;
for k = 1:numel(dims)
    v(k) = mod(r, dims(k));
    r = floor(r / dims(k));
end
end
