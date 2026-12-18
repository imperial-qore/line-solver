function [QN,UN,RN,TN,CN,XN,totiter] = solver_mam_basic(sn, options)
% [Q,U,R,T,C,X] = SOLVER_MAM_BASIC(QN, PH, OPTIONS)

% This solver uses MAM to solve queues in isolation, but simplifies the
% traffic equations by using visits to rescale the flows into the queue
% inputs.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

config = options.config;
tol = options.tol;

PH = sn.proc;
%% generate local state spaces
I = sn.nnodes;
M = sn.nstations;
K = sn.nclasses;
C = sn.nchains;
N = sn.njobs';
V = cellsum(sn.visits);
S = 1./sn.rates;
Strue = S; % service times as declared, used to report utilization below
Lchain = sn_get_demands_chain(sn);

% SLC interference via inflated service time; see _kb/06-solver-catalog.md for rationale
slcjobs = zeros(M,1);
for k=1:K
    if sn.isslc(k)
        ist_k = sn.refstat(k);
        if isfinite(sn.nservers(ist_k))
            slcjobs(ist_k) = slcjobs(ist_k) + sn.njobs(k);
        end
    end
end
for ist=1:M
    if slcjobs(ist) > 0
        for k=1:K
            if ~sn.isslc(k)
                S(ist,k) = S(ist,k)*(1+slcjobs(ist));
            end
        end
        % The chain demands drive the throughput fixed point and must be
        % consistent with the inflated service times.
        Lchain(ist,:) = Lchain(ist,:)*(1+slcjobs(ist));
    end
end

QN = zeros(M,K);
UN = zeros(M,K);
RN = zeros(M,K);
TN = zeros(M,K);
CN = zeros(1,K);
XN = zeros(1,K);

% Track stations using exact MAP/D/c solver (skip post-processing for these)
mapdcStations = false(M, 1);

pie = {};
D0 = {};

lambda = zeros(1,C);
chainSysArrivals = cell(1,C);
TN_1 = TN+Inf;

it = 0;

% open queueing system (one node is the external world)
% first build the joint arrival process
for ist=1:M
    switch sn.sched(ist)
        case {SchedStrategy.FCFS, SchedStrategy.HOL, SchedStrategy.FCFSPRPRIO, SchedStrategy.PS}
            for k=1:K
                % Skip Det processes - they will be handled by qsys_mapdc
                if sn.procid(ist, k) == ProcessType.DET
                    % For Det, we don't need MAP representation since we use exact solver
                    pie{ist}{k} = [];
                    D0{ist,k} = [];
                    continue;
                end
                % divide service time by nservers, surrogate delay in tandem;
                % ME/RAP rescaled by rate alone, see _kb/06-solver-catalog.md for rationale
                if sn.procid(ist, k) == ProcessType.ME || sn.procid(ist, k) == ProcessType.RAP
                    ratio = map_mean(PH{ist}{k}) / (S(ist,k)/sn.nservers(ist));
                    PH{ist}{k} = {PH{ist}{k}{1}*ratio, PH{ist}{k}{2}*ratio};
                else
                    PH{ist}{k} = map_scale(PH{ist}{k}, S(ist,k)/sn.nservers(ist));
                end
                pie{ist}{k} = map_pie(PH{ist}{k});
                D0{ist,k} = PH{ist}{k}{1};
                if any(isnan(D0{ist,k}))
                    D0{ist,k} = -GlobalConstants.Immediate;
                    pie{ist}{k} = 1;
                    PH{ist}{k} = map_exponential(GlobalConstants.Immediate);
                end
            end
    end
end % i

isOpen = false;
isClosed = false;
if any(isinf(sn.njobs))
    isOpen = true;
end
if any(isfinite(sn.njobs))
    isClosed = true;
end
isMixed = isOpen & isClosed;

% SLC chains excluded from the throughput fixed point; see _kb/06-solver-catalog.md for rationale
isslcchain = false(1,C);
for c=1:C
    isslcchain(c) = all(sn.isslc(sn.inchain{c}));
end

lambdas_inchain = cell(1,C);
refstatchain = sn_get_refstat_chain(sn);
for c=1:C
    inchain = sn.inchain{c};
    lambdas_inchain{c} = sn.rates(refstatchain(c),inchain);
    %lambdas_inchain{c} = lambdas_inchain{c}(isfinite(lambdas_inchain{c}));
    lambda(c) = sum(lambdas_inchain{c}(isfinite(lambdas_inchain{c})));
    if isslcchain(c)
        lambda(c) = 0;
        lambdas_inchain{c} = zeros(1,length(inchain));
    end
    ist = refstatchain(c); % the chain anchor, see sn_get_refstat_chain
    if isinf(sum(sn.njobs(inchain))) % if open chain
        % ist here is the source
        % assemble a MMAP for the arrival process from all classes
        for k=1:K
            if isnan(PH{ist}{k}{1})
                PH{ist}{k} = map_exponential(Inf); % no arrivals from this class
            end
        end
        inchain = sn.inchain{c};
        k = inchain(1);
        chainSysArrivals{c} = {PH{ist}{k}{1},PH{ist}{k}{2},PH{ist}{k}{2}};
        for ki=2:length(inchain)
            k = inchain(ki);
            if isnan(PH{ist}{k}{1})
                PH{ist}{k} = map_exponential(Inf); % no arrivals from this class
            end
            chainSysArrivals{c} = mmap_super_safe({chainSysArrivals{c},{PH{ist}{k}{1},PH{ist}{k}{2},PH{ist}{k}{2}}}, config.space_max, 'default');
        end
        TN(ist,inchain') = lambdas_inchain{c};
    end
end

sd = isfinite(sn.nservers);

isclosedchain = false(1,C);
isopenchain = false(1,C);
for c=1:C
    isopenchain(c) = isinf(sum(sn.njobs(sn.inchain{c})));
    isclosedchain(c) = ~isopenchain(c) && ~isslcchain(c);
end
% Mixed-network backoff differs from uniform 1/Umax; see _kb/06-solver-catalog.md for rationale
ismixed = any(isclosedchain) && any(isopenchain);
openK = false(1,K);    % classes of open chains
closedK = false(1,K);  % classes of closed (non-SLC) chains
for c=1:C
    openK(sn.inchain{c}) = isopenchain(c);
    closedK(sn.inchain{c}) = isclosedchain(c);
end
% Closed chains claim only the capacity open traffic leaves free; stay inside
% the stability region (see _kb/06-solver-catalog.md for rationale)
Ulim = 1 - GlobalConstants.CoarseTol;

% Stations already flagged as carrying a non-phase-type service process, scoped
% to this solve so the fixed-point iteration reports each station once while
% every new model is still warned about.
meWarned = false(1, M);
carWarned = false(1, M);

while max(max(abs(TN-TN_1))) > tol && it <= options.iter_max %#ok<max>
    if it > 0 && lineTimeoutExceeded()
        break % wall-clock budget: keep the last outer iterate
    end
    it = it + 1;
    TN_1 = TN;
    % omitnan: a class Disabled at a station has UN = NaN there; a plain sum made
    % the row NaN, max returned NaN, the gate below failed and closed lambda stayed
    % frozen at N/sum(L) (see _kb/06-solver-catalog.md).
    Umax = max(sum(UN(sd,:),2,'omitnan'));
    if ismixed || Umax < 1
        for c=1:C
            inchain = sn.inchain{c};
            if isclosedchain(c)
                Nc = sum(sn.njobs(inchain)); % closed population
                QNc = max(tol, sum(sum(QN(:,inchain),2,"omitnan"))); %#ok<NANSUM>
                TNlb = Nc./sum(Lchain(:,c));
                if it == 1
                    lambda(c) = TNlb; % lower bound
                else
                    lambda(c) = lambda(c) * it/options.iter_max + (Nc / QNc)  * lambda(c) * (options.iter_max-it)/options.iter_max; % iteration-averaged regula falsi;
                end
            end
        end
    end
    if ismixed
        % Back closed chains onto the busiest station's residual capacity;
        % see _kb/06-solver-catalog.md for rationale
        Uchain  = Lchain(sd,:) .* lambda;
        Uopen   = sum(Uchain(:,~isclosedchain), 2);
        Uclosed = sum(Uchain(:, isclosedchain), 2);
        binding = Uclosed > tol;
        if any(binding)
            theta = min((Ulim - Uopen(binding)) ./ Uclosed(binding));
            if theta < 1
                lambda(isclosedchain) = lambda(isclosedchain) * max(0, theta);
            end
        end
    elseif any(isclosedchain)
        % A closed model keeps its iterate strictly inside the stability
        % region, as the mixed branch does. Three things used to break
        % without it. The first iterate N/L is a per-chain bound whose SUM
        % can overload a shared station (2 + 0.71 against capacity gave
        % utilisation 1.57 and a NaN in lyap under MMAPPH1NPPR/MMAPPH1PRPR,
        % which have no saturation gate). The 1/Umax rescale lands on
        % utilisation 1 - 2e-16, where the priority analyses return rounding
        % noise of order 1e7. And on a multi-class FCFS station the recomputed
        % Umax is 1 in exact arithmetic and 1.0 or 1-eps in double, so the
        % loop left on a rounding coin flip and one ulp upstream moved QLen
        % by 1-13% between codebases.
        Uimpl = max(sum(Lchain(sd,:) .* lambda, 2) ./ sn.nservers(sd));  % per-server, as UN is
        if Uimpl > Ulim
            lambda = lambda * Ulim/Uimpl;
        end
    elseif Umax >= 1
        lambda = lambda * 1/Umax;
    end

    for c=1:C
        inchain = sn.inchain{c};
        if isslcchain(c)
            % SLC vanishing-rate arrival surrogate; see _kb/06-solver-catalog.md for rationale
            chainSysArrivals{c} = mmap_exponential(GlobalConstants.Zero);
        elseif ~isinf(sum(sn.njobs(inchain)))
            % Closed chain: Poisson surrogate at current throughput iterate;
            % see _kb/06-solver-catalog.md for rationale
            chainSysArrivals{c} = mmap_exponential(lambda(c));
        end
        for m=1:M
            TN(m,inchain) = V(m,inchain) .* lambda(c);
        end
    end

    for ind=1:I
        if sn.isstation(ind)
            ist = sn.nodeToStation(ind);
            switch sn.nodetype(ind)
                case NodeType.Join
                    for c=1:C
                        inchain = sn.inchain{c};
                        for k=inchain
                            fanin = nnz(sn.rtnodes(:, (ind-1)*K+k));
                            TN(ist,k) = lambda(c)*V(ist,k)/fanin;
                            UN(ist,k) = 0;
                            QN(ist,k) = 0;
                            RN(ist,k) = 0;
                        end
                    end
                otherwise
                    switch sn.sched(ist)
                        case SchedStrategy.INF
                            for c=1:C
                                inchain = sn.inchain{c};
                                for k=inchain
                                    if V(ist,k) == 0
                                        % Non-visiting class NaN guard; see _kb/06-solver-catalog.md for rationale
                                        TN(ist,k) = 0;
                                        UN(ist,k) = 0;
                                        QN(ist,k) = 0;
                                        RN(ist,k) = 0;
                                        continue;
                                    end
                                    TN(ist,k) = lambda(c)*V(ist,k);
                                    % INF station: U = QLen = TN*S (no /c), single-V Little;
                                    % see _kb/06-solver-catalog.md for rationale
                                    UN(ist,k) = S(ist,k)*TN(ist,k);
                                    QN(ist,k) = TN(ist,k).*S(ist,k);
                                    RN(ist,k) = QN(ist,k)/TN(ist,k);
                                end
                            end
                        case SchedStrategy.PS
                            for c=1:C
                                inchain = sn.inchain{c};
                                for k=inchain
                                    if V(ist,k) == 0
                                        % Non-visiting class NaN guard; see _kb/06-solver-catalog.md for rationale
                                        TN(ist,k) = 0;
                                        UN(ist,k) = 0;
                                        continue;
                                    end
                                    TN(ist,k) = lambda(c)*V(ist,k);
                                    % Utilization Law: a c-server station holds TN*S/c of its capacity.
                                    UN(ist,k) = S(ist,k)*TN(ist,k)/sn.nservers(ist);
                                end
                                %Nc = sum(sn.njobs(inchain)); % closed population
                                Uden = min([1-GlobalConstants.FineTol,sum(UN(ist,:))]);
                                for k=inchain
                                    if V(ist,k) == 0
                                        QN(ist,k) = 0;
                                        RN(ist,k) = 0;
                                        continue;
                                    end
                                    %QN(ist,k) = (UN(ist,k)-UN(ist,k)^(Nc+1))/(1-Uden); % geometric bound type approximation
                                    QN(ist,k) = UN(ist,k)/(1-Uden);
                                    RN(ist,k) = QN(ist,k)/TN(ist,k);
                                end
                            end
                            % A BOUNDED PS station. The formula above is the
                            % infinite-buffer one, and this arm used to be the
                            % only one never to read the buffer, so setCapacity
                            % changed nothing and at rho >= 1 every capacity
                            % reported ~1e8 jobs. A multiclass PS queue is a
                            % symmetric (insensitive) queue, so under Poisson
                            % arrivals with a shared bound K its total
                            % population is that of M/M/min(c,K)/K at the
                            % offered load a = sum_k TN_k S_k, each class
                            % holding its load share a_k/a of E[N], and every
                            % class losing the arrivals that find K jobs.
                            capK = sn_get_buffer_size(sn, ist);
                            if isfinite(capK)
                                [QN(ist,:), UN(ist,:), RN(ist,:), TN(ist,:)] = mam_basic_ps_finite_cap( ...
                                    TN(ist,:), S(ist,:), V(ist,:), sn.nservers(ist), capK);
                            end
                        case SchedStrategy.LCFSPR
                            % MMAP[K]/G[K]/1 LCFS-PR, Takine's matrix product
                            % form: exact for the station in isolation, so no
                            % surrogate delay and no response-time floor.
                            rates = cell(M,C);
                            [aggrArrivalAtNode, rates(ist,:)] = mam_basic_station_arrival(sn, ist, V, lambda, chainSysArrivals, config);
                            [Qlcfs, Rlcfs, lamK, carWarned(ist)] = mam_basic_lcfspr(sn, ist, S, Strue, PH, ...
                                aggrArrivalAtNode, rates(ist,:), carWarned(ist), options);
                            for k=1:K
                                TN(ist,k) = lamK(k);
                                UN(ist,k) = TN(ist,k) * S(ist,k);
                                QN(ist,k) = Qlcfs(k);
                                RN(ist,k) = Rlcfs(k);
                            end
                            mapdcStations(ist) = true;
                        case {SchedStrategy.FCFS, SchedStrategy.HOL, SchedStrategy.FCFSPRPRIO}
                            rates = cell(M,C);
                            mapdcUsed = false;  % Flag for exact MAP/D/c solver
                            finiteCapUsed = false;  % Flag for finite-capacity truncate-and-renormalize
                            finiteCapLossPerClass = [];  % per-class loss, exact MMAP/G/1/K branch only
                            [aggrArrivalAtNode, rates(ist,:)] = mam_basic_station_arrival(sn, ist, V, lambda, chainSysArrivals, config);
                            Qret = cell(1,K);
                            if any(sn.classprio ~= sn.classprio(1)) && ~carWarned(ist) ...
                                    && (sn.sched(ist)==SchedStrategy.HOL || sn.sched(ist)==SchedStrategy.FCFSPRPRIO)
                                corrSvcP = mam_corr_service_classes(sn, ist, PH, K);
                                if any(corrSvcP)
                                    % The carried-phase lifting splits a class into one mark per
                                    % (start, landing) pair, and the priority analyses rank marks
                                    carWarned(ist) = true;
                                    line_warning_always(mfilename, ...
                                        ['Station %s has a correlated MAP service (class %s) under class priorities. ', ...
                                        'The priority analysis reads it through its renewal marginal, which discards ', ...
                                        'the autocorrelation; SolverCTMC carries it exactly.'], ...
                                        sn.nodenames{sn.stationToNode(ist)}, strjoin(sn.classnames(corrSvcP), ', '));
                                end
                            end
                            if (sn.sched(ist)==SchedStrategy.HOL && any(sn.classprio ~= sn.classprio(1))) % if priorities are not identical; sched holds numeric ids so == must be used (strcmp on numerics is always false)
                                [uK,iK] = unique(sn.classprio);
                                % BUTools convention: D1=lowest priority, DK=highest priority
                                % LINE convention: lower value = higher priority
                                % unique() returns ascending order, so we need to reverse for BUTools
                                iK = flipud(iK(:));
                                if length(uK) == length(sn.classprio) % if all priorities are different
                                    [Qret{iK'}] = MMAPPH1NPPR({aggrArrivalAtNode{[1;2+iK]}}, {pie{ist}{iK}}, {D0{ist,iK}}, 'ncMoms', 1);
                                else
                                    line_error('LINE:unsupported:Structure', mfilename,'Solver MAM requires either identical priorities or all distinct priorities');
                                end
                            elseif (sn.sched(ist)==SchedStrategy.FCFSPRPRIO && any(sn.classprio ~= sn.classprio(1))) % FCFS preemptive resume priority
                                [uK,iK] = unique(sn.classprio);
                                % BUTools convention: D1=lowest priority, DK=highest priority
                                % LINE convention: lower value = higher priority
                                % unique() returns ascending order, so we need to reverse for BUTools
                                iK = flipud(iK(:));
                                if length(uK) == length(sn.classprio) % if all priorities are different
                                    [Qret{iK'}] = MMAPPH1PRPR({aggrArrivalAtNode{[1;2+iK]}}, {pie{ist}{iK}}, {D0{ist,iK}}, 'ncMoms', 1);
                                else
                                    line_error('LINE:unsupported:Structure', mfilename,'Solver MAM requires either identical priorities or all distinct priorities');
                                end
                            else
                                aggrUtil = sum(mmap_lambda(aggrArrivalAtNode)./(GlobalConstants.FineTol+sn.rates(ist,1:K)*sn.nservers(ist)), 'omitnan');   %% to debug
                                aggrLambda = mmap_lambda(aggrArrivalAtNode);
                                if aggrUtil < 1-GlobalConstants.FineTol
                                    if any(isinf(N))
                                        % Check for MAP/D/c: single-class open model with deterministic service
                                        isMapDc = (K == 1) && (sn.procid(ist, 1) == ProcessType.DET);
                                        % Check for D/M/c: single-class open, exp service at this queue,
                                        % and a Source whose DETERMINISTIC output is the whole arrival
                                        % stream here. A DET station that is not that Source carries a
                                        % service law, not an inter-arrival law, and its departures are
                                        % not deterministic at all.
                                        isDMc = false;
                                        dmcSourceIdx = -1;
                                        if K == 1 && ~isMapDc && sn.procid(ist, 1) == ProcessType.EXP
                                            for jst = 1:sn.nstations
                                                if jst ~= ist && sn.procid(jst, 1) == ProcessType.DET ...
                                                        && mam_source_feeds_station(sn, jst, ist)
                                                    isDMc = true;
                                                    dmcSourceIdx = jst;
                                                    break;
                                                end
                                            end
                                        end
                                        % Check for PH/M/c: single-class open, exp service at this queue,
                                        % source has PH inter-arrivals (Erlang/Coxian/MAP/PH/...).
                                        % Covers both c=1 (PH/M/1) and c>1 (PH/M/c via matrix-geometric).
                                        isPhM1 = false;
                                        phM1SourceIdx = -1;
                                        if K == 1 && ~isMapDc && ~isDMc && sn.procid(ist, 1) == ProcessType.EXP ...
                                                && isfinite(sn.nservers(ist)) && sn.nservers(ist) >= 1
                                            for jst = 1:sn.nstations
                                                if jst == ist
                                                    continue;
                                                end
                                                srcProc = sn.procid(jst, 1);
                                                if srcProc ~= ProcessType.EXP && srcProc ~= ProcessType.DET ...
                                                        && srcProc ~= ProcessType.IMMEDIATE && srcProc ~= ProcessType.DISABLED
                                                    % PH/M/c gate is RENEWAL, not non-exponential;
                                                    % see _kb/06-solver-catalog.md for rationale
                                                    if ~mam_srcproc_is_renewal(sn, jst)
                                                        continue;
                                                    end
                                                    % ... and the law must BE the arrival stream here;
                                                    % see _kb/06-solver-catalog.md for rationale
                                                    if ~mam_source_feeds_station(sn, jst, ist)
                                                        continue;
                                                    end
                                                    isPhM1 = true;
                                                    phM1SourceIdx = jst;
                                                    break;
                                                elseif srcProc == ProcessType.EXP && sn.nservers(ist) > 1 ...
                                                        && sn.nstations == 2 ...
                                                        && sn.nodetype(sn.stationToNode(jst)) == NodeType.Source
                                                    % M/M/c: the single-fast-server surrogate used by the
                                                    % generic path is inexact for c>1; dispatch to the exact
                                                    % PH/M/c matrix-geometric solver (Erlang-C result)
                                                    isPhM1 = true;
                                                    phM1SourceIdx = jst;
                                                    break;
                                                end
                                            end
                                        end
                                        % Check for MAP/M/c: single-class open, exp service at this
                                        % queue, c>1 servers, and an aggregate arrival stream that the
                                        % PH/M/c gate above refused because it is NOT renewal. The
                                        % generic path would answer such a station with the
                                        % single-fast-server surrogate, which ignores the arrival
                                        % correlation; Q-MAM's level-dependent QBD is exact.
                                        isMapMc = false;
                                        if K == 1 && ~isMapDc && ~isDMc && ~isPhM1 ...
                                                && sn.procid(ist, 1) == ProcessType.EXP ...
                                                && isfinite(sn.nservers(ist)) && sn.nservers(ist) > 1
                                            isMapMc = true;
                                        end
                                        % Finite buffer takes precedence over infinite-buffer
                                        % closed forms; see _kb/06-solver-catalog.md for rationale
                                        % The gate must be a buffer that can BIND, not a finite
                                        % sn.cap: refreshCapacity derives one from the chain
                                        % population for every closed model, and isfinite alone
                                        % sent every closed station into the loss branch
                                        isFiniteCap = isfinite(sn_get_buffer_size(sn, ist));
                                        if isFiniteCap
                                            isPhM1 = false;
                                            isDMc = false;
                                            isMapDc = false;
                                            isMapMc = false;
                                        end
                                        if isPhM1
                                            muQ = 1.0 / S(ist, 1);
                                            try
                                                phPair = sn.proc{phM1SourceIdx}{1};
                                                D0_ph = phPair{1};
                                                D1_ph = phPair{2};
                                                pie_src = map_pie({D0_ph, D1_ph});
                                                phm1Result = qsys_phmc(pie_src, D0_ph, muQ, sn.nservers(ist));
                                                Qret{1} = phm1Result.meanQueueLength;
                                                mapdcUsed = true;
                                                mapdcStations(ist) = true;
                                                line_debug(options, 'Using exact PH/M/%d solver: Q=%.4f, W=%.4f', ...
                                                    sn.nservers(ist), phm1Result.meanQueueLength, phm1Result.meanWaitingTime);
                                            catch ME
                                                % exact solver declined (LINE:* or id-less third-party error()); any other id is a fault
                                                if ~isempty(ME.identifier) && ~startsWith(ME.identifier, 'LINE:')
                                                    rethrow(ME);
                                                end
                                                isPhM1 = false;
                                            end
                                        end
                                        if isDMc
                                            muQ = 1.0 / S(ist, 1);
                                            lamD = sn.rates(dmcSourceIdx, 1);
                                            try
                                                dmcResult = qsys_dmc(lamD, muQ, sn.nservers(ist));
                                                Qret{1} = dmcResult.meanQueueLength;
                                                mapdcUsed = true;  % skip surrogate delay correction
                                                mapdcStations(ist) = true;
                                                line_debug(options, 'Using exact D/M/%d solver: Q=%.4f, W=%.4f', ...
                                                    sn.nservers(ist), dmcResult.meanQueueLength, dmcResult.meanWaitingTime);
                                            catch ME
                                                % exact solver declined (LINE:* or id-less third-party error()); any other id is a fault
                                                if ~isempty(ME.identifier) && ~startsWith(ME.identifier, 'LINE:')
                                                    rethrow(ME);
                                                end
                                                isDMc = false;
                                            end
                                        end
                                        if isMapMc
                                            % Exact MAP/M/c: level-dependent QBD below level c,
                                            % matrix-geometric above it
                                            D0_arr = aggrArrivalAtNode{1};
                                            D1_arr = aggrArrivalAtNode{2};
                                            muQ = 1.0 / S(ist, 1);
                                            try
                                                mapmcResult = qsys_mapmc(D0_arr, D1_arr, muQ, sn.nservers(ist));
                                                Qret{1} = mapmcResult.meanQueueLength;
                                                mapdcUsed = true;
                                                mapdcStations(ist) = true;
                                                line_debug(options, 'Using exact MAP/M/%d solver: Q=%.4f, W=%.4f', ...
                                                    sn.nservers(ist), mapmcResult.meanQueueLength, mapmcResult.meanWaitingTime);
                                            catch ME
                                                % exact solver declined (LINE:* or id-less third-party error()); any other id is a fault
                                                if ~isempty(ME.identifier) && ~startsWith(ME.identifier, 'LINE:')
                                                    rethrow(ME);
                                                end
                                                isMapMc = false;
                                            end
                                        end
                                        % Exact MAP/PH/c: the branches above cover c>1 only for
                                        % EXPONENTIAL service. With a phase-type service law the
                                        % generic path scales the service by nservers and adds a
                                        % surrogate delay, which is an approximation; the multiset
                                        % QBD is exact. The service law must be RENEWAL, since the
                                        % configuration blocks restart each freed server at alpha.
                                        isMapPhc = false;
                                        isMapMapc = false;
                                        if ~isMapDc && ~isDMc && ~isPhM1 && ~isMapMc && ~isFiniteCap ...
                                                && K == 1 && isfinite(sn.nservers(ist)) && sn.nservers(ist) > 1 ...
                                                && sn.procid(ist, 1) ~= ProcessType.DET ...
                                                && sn.procid(ist, 1) ~= ProcessType.ME ...
                                                && sn.procid(ist, 1) ~= ProcessType.RAP ...
                                                && ~isempty(PH{ist}{1})
                                            svcTrue = map_scale(PH{ist}{1}, S(ist, 1));
                                            if mam_is_renewal_map(svcTrue{1}, svcTrue{2})
                                                isMapPhc = true;
                                            else
                                                % A CORRELATED service at c > 1 servers: the
                                                % multiset QBD over (current, landing) pairs with
                                                % the carried phase is exact, where the renewal
                                                % marginal would discard the autocorrelation
                                                isMapMapc = true;
                                            end
                                        end
                                        if isMapMapc
                                            try
                                                mapmapcResult = qsys_mapmapc(aggrArrivalAtNode{1}, ...
                                                    aggrArrivalAtNode{2}, svcTrue{1}, svcTrue{2}, ...
                                                    sn.nservers(ist), 'numWMoms', 1);
                                                Qret{1} = mapmapcResult.meanQueueLength;
                                                mapdcUsed = true;
                                                mapdcStations(ist) = true;
                                                line_debug(options, 'Using exact MAP/MAP/%d solver: Q=%.4f, W=%.4f', ...
                                                    sn.nservers(ist), mapmapcResult.meanQueueLength, ...
                                                    mapmapcResult.meanWaitingTime);
                                            catch ME
                                                % Too many configurations for the level blocks:
                                                % the station falls to the carried-phase surrogate
                                                % below, which says so by name
                                                line_debug(options, 'MAP/MAP/%d not available: %s', ...
                                                    sn.nservers(ist), ME.message);
                                                isMapMapc = false;
                                            end
                                        end
                                        if isMapPhc
                                            try
                                                mapphcResult = qsys_mapphc(aggrArrivalAtNode{1}, ...
                                                    aggrArrivalAtNode{2}, map_pie(svcTrue), svcTrue{1}, ...
                                                    sn.nservers(ist), 'numWMoms', 1);
                                                Qret{1} = mapphcResult.meanQueueLength;
                                                mapdcUsed = true;
                                                mapdcStations(ist) = true;
                                                line_debug(options, 'Using exact MAP/PH/%d solver: Q=%.4f, W=%.4f', ...
                                                    sn.nservers(ist), mapphcResult.meanQueueLength, ...
                                                    mapphcResult.meanWaitingTime);
                                            catch ME
                                                % exact solver declined (LINE:* or id-less third-party error()); any other id is a fault
                                                if ~isempty(ME.identifier) && ~startsWith(ME.identifier, 'LINE:')
                                                    rethrow(ME);
                                                end
                                                isMapPhc = false;
                                            end
                                        end
                                        if isPhM1 || isDMc || isMapMc || isMapPhc || isMapMapc
                                            % handled above; skip the MAP/D/c, finite-cap, and MMAPPH1FCFS branches
                                        elseif isMapDc
                                            % Use exact MAP/D/c solver from Q-MAM
                                            D0_arr = aggrArrivalAtNode{1};
                                            D1_arr = aggrArrivalAtNode{2};
                                            detServiceTime = S(ist, 1);  % 1/rate = service time
                                            numServers = sn.nservers(ist);

                                            mapdcResult = qsys_mapdc(D0_arr, D1_arr, detServiceTime, numServers);
                                            Qret{1} = mapdcResult.meanQueueLength;
                                            % Store result for later use to skip surrogate delay adjustment
                                            mapdcUsed = true;
                                            mapdcStations(ist) = true;  % Mark for skipping post-processing
                                            line_debug('Using exact MAP/D/%d solver: Q=%.4f, W=%.4f', ...
                                                numServers, mapdcResult.meanQueueLength, mapdcResult.meanWaitingTime);
                                        elseif isFiniteCap
                                            % Finite-buffer FCFS. Detect exact M/M/c/K
                                            % (Poisson arrivals + same exp service across
                                            % classes); else use MMAP[K]/PH[K]/1/FCFS
                                            % truncate-and-renormalize approximation.
                                            mapdcUsed = false;
                                            capK = sn.cap(ist);
                                            finiteCapLossPerClass = [];
                                            [isMmck, muMmck] = mam_detect_mmck(sn, ist, K, aggrArrivalAtNode);
                                            if isMmck
                                                aggrLambdaTotal = sum(aggrLambda, 'omitnan');
                                                exactRes = qsys_mmck(aggrLambdaTotal, muMmck, sn.nservers(ist), capK);
                                                finiteCapMeanQ = exactRes.meanQueueLength;
                                                finiteCapLossProb = exactRes.lossProbability;
                                                finiteCapP0 = exactRes.queueLengthDist(1);
                                                line_debug('Using exact M/M/%d/%d: Q=%.4f, ploss=%.4f', ...
                                                    sn.nservers(ist), capK, finiteCapMeanQ, finiteCapLossProb);
                                            elseif sn.nservers(ist) == 1
                                                % Exact MMAP[K]/G/1/K with per-class loss ratio;
                                                % see _kb/06-solver-catalog.md for rationale
                                                svcMix = mam_svc_mixture({aggrArrivalAtNode{[1,3:end]}}, ...
                                                    {pie{ist}{:}}, {D0{ist,:}});
                                                exRes = qsys_mmapg1k(aggrArrivalAtNode{1}, ...
                                                    aggrArrivalAtNode(3:end), svcMix, capK);
                                                finiteCapMeanQ = exRes.meanQueueLength;
                                                finiteCapLossProb = exRes.lossAggregate;
                                                finiteCapLossPerClass = exRes.lossRatio;
                                                finiteCapP0 = exRes.p0;
                                                line_debug('Using exact MMAP/G/1/%d: Q=%.4f, ploss=%.4f, per-class ploss=%s', ...
                                                    capK, finiteCapMeanQ, finiteCapLossProb, mat2str(finiteCapLossPerClass, 4));
                                            else
                                                [meanQ_fc, lossProb_fc, p_norm_fc] = mam_truncate_renorm( ...
                                                    {aggrArrivalAtNode{[1,3:end]}}, {pie{ist}{:}}, {D0{ist,:}}, capK);
                                                finiteCapMeanQ = meanQ_fc;
                                                finiteCapLossProb = lossProb_fc;
                                                finiteCapP0 = p_norm_fc(1);
                                                line_debug('Using MMAP/PH/%d/%d truncate-renorm: Q=%.4f, ploss=%.4f', ...
                                                    sn.nservers(ist), capK, meanQ_fc, lossProb_fc);
                                            end
                                            finiteCapUsed = true;
                                            for k=1:K
                                                Qret{k} = NaN;  % filled per class in result loop
                                            end
                                            mapdcStations(ist) = true;  % skip surrogate delay 2nd pass
                                        elseif sn.hassetup(ist)
                                            % Open setup/delay-off via qbd_setupdelayoff; nodeparam
                                            % is NODE-indexed; see _kb/06-solver-catalog.md for rationale
                                            mapdcUsed = false;
                                            alpharate = map_lambda(sn.nodeparam{sn.stationToNode(ist)}{end}.setupTime);
                                            alphascv = map_scv(sn.nodeparam{sn.stationToNode(ist)}{end}.setupTime);
                                            betarate = map_lambda(sn.nodeparam{sn.stationToNode(ist)}{end}.delayoffTime);
                                            betascv = map_scv(sn.nodeparam{sn.stationToNode(ist)}{end}.delayoffTime);
                                            mu_k = zeros(1, K);
                                            lambda_k = zeros(1, K);
                                            active_k = false(1, K);
                                            for k=1:K
                                                pie_k = pie{ist}{k};
                                                if ~isempty(pie_k) && ~isnan(pie_k(1))
                                                    mu_k(k) = 1 / (pie_k * inv(-D0{ist,k}) * ones(size(pie_k))');
                                                    c = find(sn.chains(:,k), 1);
                                                    lambda_k(k) = rates{ist,c}(k);
                                                    active_k(k) = true;
                                                end
                                            end
                                            rho_k = lambda_k ./ mu_k;
                                            rho_k(~active_k) = 0;
                                            rho_total = sum(rho_k);
                                            if rho_total > 0
                                                % Aggregate service rate, split queue by load;
                                                % see _kb/06-solver-catalog.md for rationale
                                                aggrLambdaTotal = sum(aggrLambda, 'omitnan');
                                                aggrRate = aggrLambdaTotal / rho_total;
                                                Q_total = qbd_setupdelayoff(aggrLambdaTotal, aggrRate, alpharate, alphascv, betarate, betascv);
                                                for k=1:K
                                                    if active_k(k)
                                                        Qret{k} = Q_total * rho_k(k) / rho_total;
                                                    else
                                                        Qret{k} = 0;
                                                    end
                                                end
                                            else
                                                for k=1:K
                                                    Qret{k} = 0;
                                                end
                                            end
                                        else
                                            mapdcUsed = false;
                                            % MMAPPH1FCFS renewal marginal vs exact MAP/MAP/1 and
                                            % RAP/RAP/1; see _kb/06-solver-catalog.md for rationale
                                            isMEorRAPsvc = any(sn.procid(ist,:) == ProcessType.ME | ...
                                                sn.procid(ist,:) == ProcessType.RAP);
                                            % RAP/RAP/1 owns a service the user DECLARED
                                            % matrix-exponential or rational. A surrogate merely
                                            % TAGGED ME by sn_nonmarkov_toph (a Uniform fit, say) is
                                            % not that station, and its declared law is the one
                                            % MMAP[K]/G[K]/1 exists to read.
                                            if isfield(sn, 'procidDeclared') && ~isempty(sn.procidDeclared)
                                                declaredMEorRAP = any(sn.procidDeclared(ist,:) == ProcessType.ME | ...
                                                    sn.procidDeclared(ist,:) == ProcessType.RAP);
                                            else
                                                declaredMEorRAP = isMEorRAPsvc;
                                            end
                                            % MMAP[K]/G[K]/1 is decided FIRST, because it is what
                                            % the ME/RAP warning below would otherwise announce a
                                            % fallback from: a station it takes is answered from the
                                            % ORIGINAL service laws through sn.lst, so no phase-type
                                            % approximation is made and there is nothing to warn of.
                                            useMmapGk1 = mam_gk1_applicable(sn, ist, K);
                                            useRapRap1 = false;
                                            if isMEorRAPsvc
                                                if declaredMEorRAP && (K == 1) && (sn.nservers(ist) == 1)
                                                    useRapRap1 = true;
                                                else
                                                    % Multi-class/server ME falls back to MMAPPH1FCFS
                                                    % with a warning; see _kb/06-solver-catalog.md for rationale
                                                    if ~meWarned(ist) && ~useMmapGk1
                                                        meWarned(ist) = true;
                                                        line_warning_always(mfilename, ...
                                                            'Station %s has a matrix-exponential or rational service process, which the RAP/RAP/1 analysis supports only with a single class at a single server (here %d classes, %g servers). Falling back to the phase-type approximation MMAPPH1FCFS, which is not exact for this service process.', ...
                                                            sn.nodenames{sn.stationToNode(ist)}, K, sn.nservers(ist));
                                                    end
                                                end
                                            end
                                            useMapMap1 = ~useRapRap1 && (K == 1) && (sn.nservers(ist) == 1) && ...
                                                (abs(map_acf(PH{ist}{1}, 1)) > GlobalConstants.CoarseTol);
                                            % Classes whose MAP service is CORRELATED. MMAPPH1FCFS
                                            % and MMAP[K]/G[K]/1 both read a class's service as an
                                            % i.i.d. sequence, so on any of these classes they
                                            % would silently drop the autocorrelation.
                                            corrSvc = false(1, K);
                                            if ~useRapRap1 && ~useMapMap1
                                                corrSvc = mam_corr_service_classes(sn, ist, PH, K);
                                            end
                                            useCarried = any(corrSvc);
                                            if useCarried
                                                useMmapGk1 = false;
                                                if ~carWarned(ist)
                                                    carWarned(ist) = true;
                                                    mam_warn_carried(sn, ist, K, corrSvc);
                                                end
                                            end
                                            if useRapRap1
                                                % qbd_raprap1 gives QLen only, RN via Little;
                                                % see _kb/06-solver-catalog.md for rationale
                                                [~, QNrap] = qbd_raprap1({aggrArrivalAtNode{1}, aggrArrivalAtNode{3}}, ...
                                                    {PH{ist}{1}{1}, PH{ist}{1}{2}});
                                                Qret{1} = QNrap;
                                            elseif useMapMap1
                                                ql = Q_CT_MAP_MAP_1(aggrArrivalAtNode{1}, aggrArrivalAtNode{3}, ...
                                                    PH{ist}{1}{1}, PH{ist}{1}{2}, 'MaxNumComp', 100000);
                                                ql = ql(:);
                                                Qret{1} = sum((0:numel(ql)-1)' .* ql);
                                            elseif useCarried
                                                % MMAP[K]/MAP[K]/1 with every correlated class's
                                                % phase carried across its own services: exact at one
                                                % server; at c > 1 it runs on the single-fast-server
                                                % surrogate (PH scaled by 1/c) and the surrogate delay
                                                % below, which mam_warn_carried has announced
                                                svcK = cell(1, K);
                                                for k = 1:K
                                                    svcK{k} = PH{ist}{k};
                                                end
                                                carRes = qsys_mmapmap1({aggrArrivalAtNode{[1,3:end]}}, svcK, 'carry', corrSvc);
                                                for k = 1:K
                                                    Qret{k} = carRes.meanQueueLength(k);
                                                end
                                                line_debug(options, 'Using MMAP[%d]/MAP[%d]/1 with carried service phases (%d marks)', ...
                                                    K, K, carRes.markCount);
                                            else
                                                % MMAP[K]/G[K]/1 whenever a class carries a service
                                                % law that is NOT phase type. MMAPPH1FCFS would read
                                                % its PH FIT out of sn.proc, which matches the mean
                                                % and, above SCV 1, nothing else; He's transform
                                                % analysis takes the original law, which sn.lst
                                                % carries. Single server only: the result is a /1.
                                                if useMmapGk1
                                                    try
                                                        svcLaws = cell(1, K);
                                                        for k = 1:K
                                                            m1 = S(ist, k);
                                                            svcLaws{k} = struct('lst', sn.lst{ist}{k}, ...
                                                                'moments', [m1, m1^2 * (1 + sn.scv(ist, k))]);
                                                        end
                                                        gkRes = qsys_mmapgk1({aggrArrivalAtNode{[1,2,3:end]}}, ...
                                                            svcLaws, 'numWMoms', 1);
                                                        for k = 1:K
                                                            Qret{k} = gkRes.lambda(k) * gkRes.meanSojournTime(k);
                                                        end
                                                        mapdcStations(ist) = true;
                                                        line_debug(options, 'Using exact MMAP[%d]/G[%d]/1 solver', K, K);
                                                    catch ME
                                                        % exact solver declined (LINE:* or id-less third-party error()); any other id is a fault
                                                        if ~isempty(ME.identifier) && ~startsWith(ME.identifier, 'LINE:')
                                                            rethrow(ME);
                                                        end
                                                        useMmapGk1 = false;
                                                    end
                                                end
                                                if ~useMmapGk1
                                                    [Qret{1:K}] = MMAPPH1FCFS({aggrArrivalAtNode{[1,3:end]}}, {pie{ist}{:}}, {D0{ist,:}}, 'ncMoms', 1);
                                                end
                                            end
                                        end
                                    else % all closed classes
                                        maxLevel = sum(N(isfinite(N)))+1;
                                        D = {aggrArrivalAtNode{[1,3:end]}};
                                        pdistr_k = cell(1,K);
                                        % "the station receives no arrivals" is a property of the
                                        % AGGREGATE stream, and map_lambda reads only its second
                                        % argument, so map_lambda(D) tested CLASS 1 alone: a station
                                        % whose class 1 is disabled fell here however busy the other
                                        % classes were. sn.rates(ist) is that same class-1 rate, so it
                                        % also divided by zero and returned Inf.
                                        aggrRate = map_lambda({aggrArrivalAtNode{1}, aggrArrivalAtNode{2}});
                                        if aggrRate < GlobalConstants.FineTol
                                            for k=1:K
                                                pdistr_k = [1-GlobalConstants.FineTol, GlobalConstants.FineTol];
                                                if sn.rates(ist,1) > 0
                                                    Qret{k} = GlobalConstants.FineTol / sn.rates(ist,1);
                                                else
                                                    Qret{k} = 0;
                                                end
                                            end
                                        else
                                            if sn.hassetup(ist)
                                                alpharate = map_lambda(sn.nodeparam{sn.stationToNode(ist)}{end}.setupTime);
                                                betarate = map_lambda(sn.nodeparam{sn.stationToNode(ist)}{end}.delayoffTime);
                                                betascv = map_scv(sn.nodeparam{sn.stationToNode(ist)}{end}.delayoffTime);
                                                lambda_k = zeros(1, K);
                                                active_k = false(1, K);
                                                for k=1:K
                                                    pie_k = pie{ist}{k};
                                                    if ~isnan(pie_k(1))
                                                        c = find(sn.chains(:,k), 1);
                                                        lambda_k(k) = rates{ist,c}(k);
                                                        active_k(k) = true;
                                                    end
                                                end
                                                if any(active_k)
                                                    % THE CLOSED VACATION QUEUE, SOLVED. What stood here
                                                    % was the per-instance cold-start race
                                                    % R = p_cold*E[setup] + S: it raced the delay-off
                                                    % against the per-instance idle time and carried NO
                                                    % queueing term, so it described a serverless
                                                    % instance pool rather than a single-server vacation
                                                    % queue and reported the SAME response time across a
                                                    % tenfold change in the setup mean (BUG-78).
                                                    % qbd_setupdelayoff_closed solves the finite
                                                    % level-dependent chain the simulator walks.
                                                    alphascv = map_scv(sn.nodeparam{sn.stationToNode(ist)}{end}.setupTime);
                                                    infstat = isinf(sn.nservers);
                                                    for k=1:K
                                                        % NaN guard: an inactive or zero-load class holds no jobs
                                                        Qret{k} = 0;
                                                    end
                                                    for cc = 1:C
                                                        inchain_c = find(sn.chains(cc,:));
                                                        if isempty(inchain_c) || ~any(active_k(inchain_c))
                                                            continue
                                                        end
                                                        Nc = sum(sn.njobs(inchain_c), 'omitnan');
                                                        if ~isfinite(Nc) || Nc <= 0
                                                            continue
                                                        end
                                                        % ZT = chain think demand per visit;
                                                        % see _kb/06-solver-catalog.md for rationale
                                                        Vtot = sum(V(ist, inchain_c));
                                                        ZT = sum(Lchain(infstat, cc), 'omitnan') / max(Vtot, GlobalConstants.FineTol);
                                                        % THE COMPLEMENTARY DELAY, not the think demand
                                                        % alone. lambda(n) = (Nc-n)/Z is exact only when
                                                        % everything away from this station is a pure
                                                        % delay; with other queues in the network the
                                                        % think demand OVERSTATES the arrival rate and
                                                        % saturates the station. Z is the mean time a
                                                        % customer currently spends away,
                                                        % (Nc - QN_here)/lambda_here at this iterate,
                                                        % floored at ZT so it can never be shorter than
                                                        % the think time it contains. On a Delay+Queue the
                                                        % two coincide at convergence.
                                                        lamHere = sum(lambda_k(inchain_c), 'omitnan');
                                                        qnHere = sum(QN(ist, inchain_c), 'omitnan');
                                                        Zc = ZT;
                                                        if lamHere > GlobalConstants.FineTol && Nc - qnHere > 0
                                                            Zc = max(ZT, (Nc - qnHere)/lamHere);
                                                        end
                                                        % One server serves the whole chain, so the
                                                        % vacation cycle is a property of the STATION: the
                                                        % chain is solved on the aggregate and split back
                                                        % by R_k = W + S_k, the decomposition the
                                                        % finite-capacity branch already uses.
                                                        svc = S(ist, inchain_c);
                                                        tnc = lambda_k(inchain_c);
                                                        tnc(~isfinite(tnc)) = 0;
                                                        svc(~isfinite(svc)) = 0;
                                                        if sum(tnc) > GlobalConstants.FineTol
                                                            Sbar = sum(tnc .* svc) / sum(tnc);
                                                        else
                                                            Sbar = mean(svc(svc > 0));
                                                        end
                                                        if isempty(Sbar) || ~isfinite(Sbar) || Sbar <= GlobalConstants.FineTol
                                                            continue
                                                        end
                                                        [QNc, Xc] = qbd_setupdelayoff_closed(Nc, Zc, 1/Sbar, ...
                                                            alpharate, alphascv, betarate, betascv);
                                                        if ~isfinite(QNc) || Xc <= 0
                                                            continue
                                                        end
                                                        Wq = max(0, QNc/Xc - Sbar);
                                                        for k = inchain_c
                                                            if active_k(k) && lambda_k(k) > 0 && isfinite(S(ist,k))
                                                                % S/c, NOT S: the loop below adds the
                                                                % surrogate-delay jobs
                                                                % TN*S*(c-1)/c back, so a full S here
                                                                % counts the service term
                                                                % (2c-1)/c times -- 1.5x at c=2,
                                                                % approaching twice as c grows. The two
                                                                % together make S, which is what Little's
                                                                % law wants and what the branch this
                                                                % replaced also produced. At c=1 the
                                                                % division is the identity, so the
                                                                % single-server results are unchanged.
                                                                % Wq itself still comes from a
                                                                % SINGLE-SERVER chain: a closed
                                                                % multiserver setup station is
                                                                % approximated, not solved, which is why
                                                                % ISCLOSEDDELAYQUEUE keeps c>1 away from
                                                                % the exact ldqbd path.
                                                                Qret{k} = lambda_k(k) * (Wq + S(ist,k)/sn.nservers(ist));
                                                            end
                                                        end
                                                    end
                                                else
                                                    for k=1:K
                                                        Qret{k} = NaN;
                                                    end
                                                end
                                            else
                                                % Capture all K per-class distributions;
                                                % see _kb/06-solver-catalog.md for rationale
                                                pdistr_all = cell(1,K);
                                                % The closed truncation needs each class's queue-length
                                                % DISTRIBUTION, and the carried-phase reduction splits a
                                                % class into marks whose counts are dependent, so only
                                                % its mean survives: a correlated service is read through
                                                % its marginal here, and said so by name.
                                                corrSvcC = mam_corr_service_classes(sn, ist, PH, K);
                                                if any(corrSvcC) && ~carWarned(ist)
                                                    carWarned(ist) = true;
                                                    line_warning_always(mfilename, ...
                                                        ['Station %s has a correlated MAP service (class %s) in a closed chain. The ', ...
                                                        'closed decomposition reads it through its renewal marginal, which discards the ', ...
                                                        'autocorrelation; method ''ldqbd'' carries it exactly on a single-class ', ...
                                                        'Delay+Queue model, and SolverCTMC on any model.'], ...
                                                        sn.nodenames{sn.stationToNode(ist)}, strjoin(sn.classnames(corrSvcC), ', '));
                                                end
                                                [pdistr_all{1:K}] = MMAPPH1FCFS(D, {pie{ist}{:}}, {D0{ist,:}}, 'ncDistr', maxLevel);
                                                Ncls = mam_chain_population(sn, N);
                                                for k=1:K
                                                    pdistr = pdistr_all{k};
                                                    Nk = Ncls(k);
                                                    pdistr_k = abs(pdistr(1:(Nk+1)));
                                                    % Truncate at the CHAIN population (a switched-into class
                                                    % declares N(k)=0), complement over truncated vector;
                                                    % see _kb/06-solver-catalog.md for rationale
                                                    pdistr_k(end) = abs(1-sum(pdistr_k(1:end-1)));
                                                    pdistr_k = pdistr_k / sum(pdistr_k(1:(Nk+1)));
                                                    Qret{k} = max(0,min(Nk,(0:Nk)*pdistr_k(1:(Nk+1))'));
                                                end
                                            end
                                        end
                                    end
                                else
                                    for k=1:K
                                        Qret{k} = sn.njobs(k);
                                    end
                                end
                            end
                            if finiteCapUsed
                                % Finite-cap per-class decomposition R_k = W_q + S_k;
                                % see _kb/06-solver-catalog.md for rationale
                                lambdaInflow = zeros(1, K);
                                for k=1:K
                                    cidx = find(sn.chains(:,k),1);
                                    lambdaInflow(k) = rates{ist,cidx}(k);
                                end
                                lambdaInflow(isnan(lambdaInflow)) = 0;
                                if ~isempty(finiteCapLossPerClass)
                                    % Exact MMAP/G/1/K branch: loss differs by class
                                    TN_eff = lambdaInflow .* (1 - finiteCapLossPerClass(1:K));
                                else
                                    TN_eff = lambdaInflow * (1 - finiteCapLossProb);
                                end
                                sumTN = sum(TN_eff);
                                if sumTN > 0
                                    Savg_eff = sum(TN_eff .* S(ist,1:K), 'omitnan') / sumTN;
                                    Wq = max(0, finiteCapMeanQ / sumTN - Savg_eff);
                                else
                                    Wq = 0;
                                end
                                for k=1:K
                                    TN(ist,k) = TN_eff(k);
                                    UN(ist,k) = TN(ist,k) * S(ist,k) / sn.nservers(ist);
                                    if TN(ist,k) > 0
                                        RN(ist,k) = Wq + S(ist,k);
                                        QN(ist,k) = TN(ist,k) * RN(ist,k);
                                    else
                                        RN(ist,k) = 0;
                                        QN(ist,k) = 0;
                                    end
                                end
                            else
                                QN(ist,:) = cell2mat(Qret);
                                for k=1:K
                                    c = find(sn.chains(:,k),1);
                                    TN(ist,k) = rates{ist,c}(k);
                                    UN(ist,k) = TN(ist,k) * S(ist,k) / sn.nservers(ist);
                                    if sn.hassetup(ist) && ~isfinite(UN(ist,k))
                                        % Unfreeze NaN-service util at setup station only;
                                        % see _kb/06-solver-catalog.md for rationale
                                        UN(ist,k) = 0;
                                    end
                                    QN(ist,k) = Qret{k};
                                    if mapdcUsed
                                        % For MAP/D/c, D/M/c, or PH/M/1, use exact results
                                        % (no surrogate delay adjustment).
                                        if isPhM1
                                            RN(ist,k) = phm1Result.meanSojournTime;
                                        elseif isDMc
                                            RN(ist,k) = dmcResult.meanSojournTime;
                                        elseif isMapMc
                                            RN(ist,k) = mapmcResult.meanSojournTime;
                                        elseif isMapPhc
                                            RN(ist,k) = mapphcResult.meanSojournTime;
                                        elseif isMapMapc
                                            RN(ist,k) = mapmapcResult.meanSojournTime;
                                        else
                                            RN(ist,k) = mapdcResult.meanSojournTime;
                                        end
                                    else
                                        % Add surrogate-delay jobs, NaN-service guard;
                                        % see _kb/06-solver-catalog.md for rationale
                                        if isfinite(S(ist,k))
                                            QN(ist,k) = QN(ist,k) + TN(ist,k)*S(ist,k) * (sn.nservers(ist)-1)/sn.nservers(ist);
                                        end
                                        RN(ist,k) = QN(ist,k) ./ TN(ist,k);
                                    end
                                end
                            end
                    end
            end
        else % not a station
            switch sn.nodetype(ind)
                case NodeType.Fork
                    %                    line_error(mfilename,'Fork nodes not supported yet by MAM solver.');
            end
        end
    end
    % Calibrate the fixed point on the REPORTED QN; see _kb/06-solver-catalog.md (MAM closed-chain population)
    [QN,RN] = mam_resptime_floor(QN, RN, TN, S, V, sn, mapdcStations);
    %it
    %max(max(abs(TN-TN_1)))
end
totiter = it + 2;
CN = sum(RN,1);
QN = abs(QN);
QN0 = QN; % fixed-point queue lengths before the population rescaling
for it=1:2 % second pass to rescale again QN based on RN correction
    for c=1:C
        inchain = sn.inchain{c};
        Nc = sum(sn.njobs(inchain));
        if isfinite(Nc)
            QNc = sum(sum(QN(:,inchain)));
            QN(:,inchain) = QN(:,inchain) * (Nc / QNc);
        end
        [QN,RN] = mam_resptime_floor(QN, RN, TN, S, V, sn, mapdcStations, inchain);
        Nc = sum(sn.njobs(inchain)); % closed population
        if Nc == 0 % if closed chain
            % Index by the chain's CLASSES, not by the chain number. QN/UN/RN/TN
            % are (nstations x nclasses) and CN/XN are (1 x nclasses), so
            % QN(:,c) zeroes whichever class happens to share the chain's index
            % -- the same class only when there is no class switching. On a
            % chain-1={C1,C2}, chain-2={C3} model with N(C3)=0 it silently wiped
            % class 2, which belongs to the OTHER chain.
            QN(:,inchain)=0;
            UN(:,inchain)=0;
            RN(:,inchain)=0;
            TN(:,inchain)=0;
            CN(inchain)=0;
            XN(inchain)=0;
        end
    end
end

% Open classes at a PS station shared with closed chains take the mixed
% product-form relation Q_r = U_r/(1-U_open)*(1+Q_closed). The in-loop open
% surrogate U_r/(1-U_tot) is this relation with Q_closed = U_c/(1-U_tot), the
% open-network estimate of the closed queue, which is sound at a station the
% closed chains do not saturate but not at their bottleneck: there the backoff
% to Ulim makes it U_c/(1-Ulim), and the open class inherited R = D/(1-Ulim)
% (1000 on mqn_singleserver_ps against 142.25 exact). Q_closed is therefore the
% fixed-point closed queue at the station, with each closed chain's population
% filled into its stations in increasing order of that queue: the stations the
% chain does not saturate keep their estimate and the bottleneck takes what is
% left of N (98.60 there against 98.595 exact). The population-rescaled QN
% is not used: on that model it floors every non-bottleneck station at R = S
% and would pull the open queues there below the exact value.
% See _kb/06-solver-catalog.md.
if ismixed
    Qcl = zeros(M,1);
    for c=find(isclosedchain)
        inchain = sn.inchain{c};
        q0 = QN0(:,inchain);
        q0(isnan(q0) | V(:,inchain) <= 0) = 0;
        qc = sum(q0,2);
        Nc = sum(sn.njobs(inchain));
        [qs, ord] = sort(qc);
        left = Nc;
        for j=1:M
            take = min(qs(j), max(0, left));
            Qcl(ord(j)) = Qcl(ord(j)) + take;
            left = left - take;
        end
    end
    for ist=1:M
        if sn.sched(ist) ~= SchedStrategy.PS || isfinite(sn_get_buffer_size(sn, ist))
            % a bounded PS station keeps the M/M/c/K answer of its arm, which
            % this unbounded product-form relation would overwrite
            continue
        end
        Uopen = min(1-GlobalConstants.FineTol, sum(UN(ist,openK)));
        for k=find(openK & V(ist,:) > 0)
            QN(ist,k) = UN(ist,k)/(1-Uopen)*(1+Qcl(ist));
            RN(ist,k) = QN(ist,k)/TN(ist,k);
        end
    end
    CN(openK) = sum(RN(:,openK),1);
end

% System throughput per class: the chain arrival rate; see _kb/06-solver-catalog.md
for c=1:C
    inchain = sn.inchain{c};
    XN(inchain) = lambda(c);
end

% SLC clamp: closed-form leftover-capacity U_slc = 1 - sum_j U_j, applied last;
% see _kb/06-solver-catalog.md for rationale
slcAll = find(sn.isslc);
if ~isempty(slcAll)
    % Non-SLC util from declared (uninflated) service time;
    % see _kb/06-solver-catalog.md for rationale
    for ist=1:M
        if slcjobs(ist) > 0
            for k=1:K
                if ~sn.isslc(k)
                    UN(ist,k) = Strue(ist,k)*TN(ist,k);
                end
            end
        end
    end
    QN(:,slcAll) = 0;
    UN(:,slcAll) = 0;
    RN(:,slcAll) = 0;
    TN(:,slcAll) = 0;
    for ist=1:M
        slck = slcAll(sn.refstat(slcAll) == ist);
        if isempty(slck)
            continue;
        end
        if isinf(sn.nservers(ist))
            % Delay station: no contention, every customer is always in
            % service, so the class completes at its full aggregate rate.
            for k=slck(:)'
                QN(ist,k) = sn.njobs(k);
                TN(ist,k) = sn.njobs(k)*sn.rates(ist,k);
                RN(ist,k) = Strue(ist,k);
                UN(ist,k) = Strue(ist,k)*TN(ist,k);
            end
        else
            nsrv = sn.nservers(ist);
            Uleft = max(0, 1 - sum(UN(ist,~sn.isslc)));
            % Several self-looping classes at one station share the free
            % capacity in proportion to the service rate they offer.
            w = sn.njobs(slck(:)').*sn.rates(ist,slck(:)');
            if sum(w) <= 0
                continue;
            end
            for i=1:numel(slck)
                k = slck(i);
                UN(ist,k) = min(Uleft*w(i)/sum(w), min(sn.njobs(k),nsrv)/nsrv);
                TN(ist,k) = sn.rates(ist,k)*UN(ist,k)*nsrv;
                QN(ist,k) = sn.njobs(k);
                if TN(ist,k) > 0
                    RN(ist,k) = QN(ist,k) ./ TN(ist,k);
                else
                    RN(ist,k) = 0;
                end
            end
        end
    end
    CN = sum(RN,1);
end
end

function [QN,RN] = mam_resptime_floor(QN, RN, TN, S, V, sn, mapdcStations, klist)
% [QN,RN] = MAM_RESPTIME_FLOOR(QN, RN, TN, S, V, SN, MAPDCSTATIONS, KLIST)
%
% Floor the per-station response time at one full service time and restate the
% queue length as Q = R*T for the classes in KLIST (all classes when omitted).
% Stations answered by an exact solver (MAP/D/c, D/M/c, PH/M/c) are left alone.
%
% This is the form in which SOLVER_MAM_BASIC reports QN and RN, so the
% closed-chain fixed point has to be calibrated against it rather than against
% the pre-floor queue lengths; see _kb/06-solver-catalog.md.

if nargin < 8 || isempty(klist)
    klist = 1:sn.nclasses;
end

for ist=1:sn.nstations
    if mapdcStations(ist)
        continue;
    end
    for k=klist(:)'
        if V(ist,k)>0
            if isinf(sn.nservers(ist))
                RN(ist,k) = S(ist,k);
            else
                RN(ist,k) = max([S(ist,k), QN(ist,k) ./ TN(ist,k)]);
            end
        else
            RN(ist,k) = 0;
        end
        QN(ist,k) = RN(ist,k) .* TN(ist,k);
    end
end
end

function [aggrArrivalAtNode, rates] = mam_basic_station_arrival(sn, ist, V, lambda, chainSysArrivals, config)
% The marked arrival process at station IST, one mark per CLASS in class order,
% built from the per-chain system arrivals thinned by the visit ratios. Shared by
% the FCFS-family and LCFS-PR branches of SOLVER_MAM_BASIC. RATES{c} holds the
% per-class arrival rates of chain c at the station.
C = sn.nchains;
rates = cell(1,C);
chainArrivalAtNode = cell(1,C);
for c=1:C %for each chain
    rates{c} = V(ist,:) .* lambda(c); % visits of classes within the chain
    inchain = find(sn.chains(c,:))';
    markProb = rates{c}(inchain) / sum(rates{c}(inchain));
    markProb(isnan(markProb)) = 0;
    chainArrivalAtNode{c} = mmap_mark(chainSysArrivals{c}, markProb);
    % Normalize only Markovian arrivals, not ME/RAP;
    % see _kb/06-solver-catalog.md for rationale
    if mam_chain_arrival_is_markovian(sn, c)
        chainArrivalAtNode{c} = mmap_normalize(chainArrivalAtNode{c});
    end
    % mmap_scale targets marks 1:C; pass chain's own visit
    % rates, skip zero-rate SLC; see _kb/06-solver-catalog.md for rationale
    tgtrates = rates{c}(inchain);
    if any(tgtrates > 0)
        chainArrivalAtNode{c} = mmap_scale(chainArrivalAtNode{c}, 1./tgtrates, 0); % non-iterative approximation
    end
    chainIsMarkovian = mam_chain_arrival_is_markovian(sn, c);
    if c == 1
        % CHAIN 1 KEEPS ITS OWN PER-CLASS MARKS. This
        % used to superpose the chain with a zero-rate
        % exponential and then take {D0, D1, D1}, which
        % LUMPS every class of chain 1 into ONE mark,
        % and then rescale that lump to the chain rate.
        % Chains 2..C contribute their per-class marks,
        % so the aggregate carried
        % 1 + sum_{c>1}|inchain_c| marks instead of K
        % and every downstream read indexed by class was
        % off. It only agreed when chain 1 held exactly
        % one class, which is why every model with a
        % class-switching chain failed outright:
        % cqn_multiserver raised "Arrays have
        % incompatible sizes" at the aggrUtil division
        % and a two-class single-chain model raised
        % "varargout{2} not assigned" inside MMAPPH1FCFS.
        %
        % The dropped 1/lc rescale was the same
        % asymmetry: chains 2..C never got one, and for a
        % single-class chain it merely repeated the
        % mmap_scale already applied above, which is why
        % removing it leaves those models bit-identical.
        aggrArrivalAtNode = chainArrivalAtNode{c};
    else
        if ~chainIsMarkovian
            % ME/RAP correlation only approximated under superposition;
            % see _kb/06-solver-catalog.md for rationale
            line_warning_always(mfilename, ...
                'Chain %d has a matrix-exponential or rational arrival process, which the superposition of several chains at station %s cannot represent exactly. Its autocorrelation is approximated by the closest Markovian arrival process.', ...
                c, sn.nodenames{sn.stationToNode(ist)});
        end
        aggrArrivalAtNode = mmap_super_safe({aggrArrivalAtNode, chainArrivalAtNode{c}}, config.space_max, 'default');
    end
end
% THE MARKS COME OUT CHAIN BY CHAIN, and every reader
% below indexes them BY CLASS: mmap_lambda(aggr) is
% divided by sn.rates(ist,1:K) and Qret{k} is a class
% slot. The concatenation [inchain{1} ... inchain{C}]
% equals 1:K only when the chains happen to partition
% the classes into ascending contiguous blocks, so the
% marks are permuted into class order here rather than
% left to that coincidence.
markorder = [];
for c=1:C
    markorder = [markorder; sn.inchain{c}(:)]; %#ok<AGROW>
end
if numel(markorder) == numel(aggrArrivalAtNode)-2 && ~issorted(markorder)
    [~,perm] = sort(markorder);
    aggrArrivalAtNode = {aggrArrivalAtNode{1}, aggrArrivalAtNode{2}, aggrArrivalAtNode{2+perm}};
end
end

function [Qk, Rk, lamK, warned] = mam_basic_lcfspr(sn, ist, S, Strue, PH, MMAP, ratesIst, warned, options)
% Per-class mean number in system and sojourn time at the LCFS-PR station IST,
% fed by the marked arrival process MMAP (one mark per class), from Takine's
% matrix product form (QSYS_MMAPGK1_LCFSPR). An open model takes the means
% directly; an all-closed one truncates each class's marginal distribution at
% its population and renormalizes, as the FCFS branch does with MMAPPH1FCFS.
K = sn.nclasses;
N = sn.njobs';
stname = sn.nodenames{sn.stationToNode(ist)};
if sn.nservers(ist) ~= 1
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['Station %s is LCFS-PR with %g servers. ' ...
        'The MAM analysis of LCFS-PR (Takine 2002) is a single-server result; use SolverCTMC or SolverJMT.'], ...
        stname, sn.nservers(ist)));
end
if isfinite(sn_get_buffer_size(sn, ist))
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['Station %s is LCFS-PR with a finite capacity, ' ...
        'which the MAM analysis of LCFS-PR does not cover; use SolverCTMC or SolverJMT.'], stname));
end
if sn.hassetup(ist)
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['Station %s is LCFS-PR with setup times, ' ...
        'which the MAM analysis of LCFS-PR does not cover; use SolverCTMC or SolverJMT.'], stname));
end
if numel(MMAP) - 2 ~= K
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['The arrival process at station %s carries %d marks ' ...
        'for %d classes.'], stname, numel(MMAP) - 2, K));
end
lamK = zeros(1, K);
for k = 1:K
    c = find(sn.chains(:, k), 1);
    lamK(k) = ratesIst{c}(k);
end
lamK(~isfinite(lamK)) = 0;
Qk = zeros(1, K);
Rk = zeros(1, K);

% Service laws. A class that DECLARES a law with no exact phase-type form is
% read through its transform sn.lst, as in MMAP[K]/G[K]/1 FCFS; every other one
% through its phase-type representation. S may be inflated over Strue by the
% self-looping-class interference, and the law is scaled with it.
nonPh = [ProcessType.DET, ProcessType.UNIFORM, ProcessType.GAMMA, ...
    ProcessType.PARETO, ProcessType.WEIBULL, ProcessType.LOGLOGISTIC, ProcessType.MASSATORIGIN, ...
    ProcessType.LOGNORMAL, ProcessType.ME];
if isfield(sn, 'procidDeclared') && ~isempty(sn.procidDeclared)
    procid = sn.procidDeclared;
else
    procid = sn.procid;
end
corrSvc = mam_corr_service_classes(sn, ist, PH, K);
if any(corrSvc) && ~warned
    warned = true;
    line_warning_always(mfilename, ...
        ['Station %s has a correlated MAP service (class %s) under LCFS-PR. The matrix product form ', ...
        'reads it through its renewal marginal, which discards the autocorrelation; SolverCTMC carries it exactly.'], ...
        stname, strjoin(sn.classnames(corrSvc), ', '));
end
svc = cell(1, K);
noLoad = struct('lst', @(s) ones(size(s)), 'moments', [0, 0]);
for k = 1:K
    if lamK(k) <= 0 || ~isfinite(S(ist, k)) || S(ist, k) <= 0
        svc{k} = noLoad;
        lamK(k) = max(lamK(k), 0);
        continue;
    end
    a = S(ist, k) / Strue(ist, k);
    if ismember(procid(ist, k), nonPh) && ~isempty(sn.lst) && numel(sn.lst) >= ist ...
            && numel(sn.lst{ist}) >= k && ~isempty(sn.lst{ist}{k})
        base = sn.lst{ist}{k};
        svc{k} = struct('lst', @(s) base(a * s), 'moments', S(ist, k));
    elseif any(isnan(PH{ist}{k}{1}(:)))
        svc{k} = noLoad;
    elseif sn.procid(ist, k) == ProcessType.ME || sn.procid(ist, k) == ProcessType.RAP
        ratio = map_mean(PH{ist}{k}) / S(ist, k);
        svc{k} = {PH{ist}{k}{1} * ratio, PH{ist}{k}{2} * ratio};
    else
        svc{k} = map_scale(PH{ist}{k}, S(ist, k));
    end
end

rho = sum(lamK .* S(ist, :), 'omitnan');
if rho >= 1 - GlobalConstants.FineTol
    for k = 1:K
        Qk(k) = sn.njobs(k);
        if lamK(k) > 0
            Rk(k) = Qk(k) / lamK(k);
        end
    end
    return;
end
if any(isinf(N))
    res = qsys_mmapgk1_lcfspr(MMAP, svc);
    Qk = res.classMeanQueueLength;
    Rk = res.meanSojournTime;
else
    Ncls = mam_chain_population(sn, N);
    res = qsys_mmapgk1_lcfspr(MMAP, svc, 'nMax', max(Ncls));
    for k = 1:K
        if lamK(k) <= 0
            continue;
        end
        Nk = Ncls(k);
        p = res.classQueueLengthDistr(k, 1:(Nk + 1));
        p(end) = abs(1 - sum(p(1:end-1)));
        p = p / sum(p);
        Qk(k) = max(0, min(Nk, (0:Nk) * p(:)));
        Rk(k) = Qk(k) / lamK(k);
    end
end
line_debug(options, 'Using MMAP[%d]/G[%d]/1 LCFS-PR solver at station %s', K, K, stname);
end

function Ncls = mam_chain_population(sn, N)
% Population of the chain each class belongs to, per class. A class's own N(k)
% does not bound how many of its jobs a station holds: in a class-switching
% chain the population sits on the reference class and every class reached by
% switching declares 0, yet can hold the whole chain. Truncating a closed
% queue-length distribution at N(k) forced those classes to an empty queue.
Ncls = N;
for c = 1:sn.nchains
    idx = find(sn.chains(c, :));
    Ncls(idx) = sum(N(idx));
end
end
