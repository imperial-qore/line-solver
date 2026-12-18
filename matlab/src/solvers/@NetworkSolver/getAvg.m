function [QNclass,UNclass,RNclass,TNclass,ANclass,WNclass] = getAvg(self,Q,U,R,T,A,W)
% [QNCLASS,UNCLASS,RNCLASS,TNCLASS,ANCLASS,WNCLASS] = GETAVG(SELF,Q,U,R,T,A,W)
%
% Compute steady-state average metrics (queue length, utilization, response time,
% throughput, arrival rate, residence time) for all stations and job classes.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

self.assertNotChainModel('getAvg');

if isa(self.model, 'LayeredNetwork')
    % per-LQN-element vectors, same convention as SolverLN getAvg; see
    % getAvgLayered, which a solver taking a LayeredNetwork overrides
    [QNclass,UNclass,RNclass,TNclass,ANclass,WNclass] = self.getAvgLayered();
    return
end

if strcmp(self.name,'SolverLDES')
    % Ahead of getStruct(), whose initial-state pass refuses an uncapped OI/PAS
    % station without naming it; see ldes_require_finite_pas_buffers.
    ldes_require_finite_pas_buffers(self.model);
end
sn = self.model.getStruct();

% A backend that keeps its own solver object (JavaBackend, lang='java') is asked
% for the averages directly, bypassing runAnalyzer and the handle filtering
% below. see LineBackend
backend = LineBackend.forSolver(self);
if ~isempty(backend) && backend.servesGetAvg
    M = sn.nstations;
    R = sn.nclasses;
    res = backend.getAvgObj(self);
    LineBackend.store(self, res);
    % Finite Capacity Region (FCR) metrics appended as pseudo-stations
    % M+1..M+F (JMT only). see _kb/06-solver-catalog.md for rationale
    if ~isempty(res.regions)
        self.result.Avg.Q(M+(1:sn.nregions),:) = res.regions.Q;
        self.result.Avg.U(M+(1:sn.nregions),:) = res.regions.U;
        self.result.Avg.R(M+(1:sn.nregions),:) = res.regions.R;
        self.result.Avg.W(M+(1:sn.nregions),:) = res.regions.W;
        self.result.Avg.T(M+(1:sn.nregions),:) = res.regions.T;
        self.result.Avg.A(M+(1:sn.nregions),:) = res.regions.A;
    end
    QNclass = reshape(res.QN,M,R);
    UNclass = reshape(res.UN,M,R);
    RNclass = reshape(res.RN,M,R);
    TNclass = reshape(res.TN,M,R);
    ANclass = reshape(res.AN,M,R);
    WNclass = reshape(res.WN,M,R);
    return
end

%%
if nargin == 1 % no parameter
    if   isempty(self.model.handles) || ~isfield(self.model.handles,'Q') || ...
            ~isfield(self.model.handles,'U') || ~isfield(self.model.handles,'R') || ...
            ~isfield(self.model.handles,'T') || ~isfield(self.model.handles,'A') || ...
            ~isfield(self.model.handles,'W')
        reset(self); % reset results in case there are partial results saved
    end
    [Q,U,R,T,A,W] = self.getAvgHandles;
elseif nargin == 2
    handlers = Q;
    [Q,U,R,T,A,W] = deal(handlers{:}); % set Q=handlers{1}, U=handlers{2}, ...
end

if isfield(self.options,'timespan')
    if isfinite(self.options.timespan(2))
        line_error('LINE:unsupported:Analysis', mfilename,'The getAvg method does not support the timespan option, use the getTranAvg method instead.');
    end
else
    self.options.timespan = [0,Inf];
end

if ~self.hasAvgResults() || ~self.options.cache
    % A non-renewal (MAP/MMPP/MMAP) process that the resolved method cannot
    % consume is solved through its random-environment image rather than
    % rejected; every other unsupported feature keeps its rejection in
    % runAnalyzer. see _kb/05-solvers-overview.md for rationale
    % A closed chain visiting a station with zero servers is trapped there;
    % see sn_zero_capacity
    [deadstat, deadwhy] = sn_zero_capacity(sn);
    if ~isempty(deadwhy)
        line_error('LINE:unsupported:Structure', mfilename, deadwhy);
    end
    if any(deadstat)
        getAvgZeroCapacity(self, sn, deadstat);
    elseif self.needsMapEnv(self.options)
        self.mapEnvApprox(self.options);
    else
        runAnalyzer(self);
    end
    % the next line is required because getAvg can alter the chain
    % structure in the presence of caches so we need to reload sn
    sn = self.model.getStruct;
    if ~self.hasAvgResults
        line_error(mfilename,'Unable to return results for this model.');
    end
end % else return cached value


M = sn.nstations;
K = sn.nclasses;

% Cells the solver left NaN on purpose; see filterMetric
unmeasured = [];
if isfield(self.result,'Avg') && isfield(self.result.Avg,'Unmeasured') ...
        && all(size(self.result.Avg.Unmeasured) == [M K])
    unmeasured = self.result.Avg.Unmeasured;
end

% Check if this is an SPN model (Places don't have response times)
hasSPN = any(sn.nodetype == NodeType.Place) || any(sn.nodetype == NodeType.Transition);

if ~isempty(R)
    RNclass = filterMetric(R, self.result.Avg.R, [], sn, K, M, unmeasured);
else
    RNclass = [];
end

if ~isempty(Q)
    % For SPNs, don't zero Q based on R because Places don't have response times
    if hasSPN
        zeroMaskQ = [];
    else
        zeroMaskQ = RNclass < 10 * GlobalConstants.FineTol;
    end
    QNclass = filterMetric(Q, self.result.Avg.Q, zeroMaskQ, sn, K, M, unmeasured);
else
    QNclass = [];
end

if ~isempty(U)
    % For SPNs, don't zero U based on R because Places don't have response times
    if hasSPN
        zeroMaskU = [];
    else
        zeroMaskU = RNclass < 10 * GlobalConstants.FineTol;
    end
    UNclass = filterMetric(U, self.result.Avg.U, zeroMaskU, sn, K, M, unmeasured);
else
    UNclass = [];
end

if ~isempty(T)
    TNclass = filterMetric(T, self.result.Avg.T, [], sn, K, M, unmeasured);
else
    TNclass = [];
end

if ~isempty(A)
    zeroMask = false(size(RNclass));
    zeroMask(sn.nodeToStation(sn.nodetype==NodeType.Source),:) = true;
    ANclass = filterMetric(A, self.result.Avg.A, zeroMask, sn, K, M, unmeasured);
else
    ANclass = [];
end

if ~isempty(W)
    WNclass = sn_get_residt_from_respt(sn, RNclass, W);
else
    WNclass = [];
end

% A JSQ/SQ dispatcher's routing row holds only the static split, so the
% stations it feeds take their arrival rate (and residence time) from flow balance.
if ~isempty(ANclass) && ~isempty(TNclass)
    [ANclass, WNclass] = sn_arvr_state_dependent_balance(sn, ANclass, TNclass, WNclass);
end

if ~isempty(UNclass)
    % Finite-server open station unstable when offered load rho >= 1: Util capped
    % at 1.0, QLen/RespT set Inf. see _kb/06-solver-catalog.md for rationale
    anyUnstable = false;
    satSt = false(size(UNclass,1),1);
    openCls = isinf(sn.njobs(:).');
    if any(openCls) && ~isempty(TNclass)
        srcStations = sn.nodeToStation(sn.nodetype==NodeType.Source);
        for i = 1:size(UNclass,1)
            c = sn.nservers(i);
            if ~isfinite(c) || c <= 0 || any(srcStations==i)
                continue % infinite-server / delay / source station
            end
            % AN ORDER-INDEPENDENT STATION IS NOT JUDGED BY sn.rates. Its rate is
            % the whole function mu(n); sn.rates holds only the single-job rate
            % mu([r]), so T/(c*rate) calls an OI M/M/3 (mu(n) = min(|n|,3), one
            % nominal server) saturated at a load of 2. Whoever solved the
            % station decided its stability from mu itself (the analytical OI
            % route reports Inf there; CTMC/LDES cap it with a buffer).
            % A Matching (FCFM) station has no server at all: its stability is
            % NCond on the compatibility graph, decided by its own solver.
            if sn.sched(i) == SchedStrategy.OI || sn.sched(i) == SchedStrategy.PAS || sn.sched(i) == SchedStrategy.FCFM
                continue
            end
            % A STATION WITH A BINDING BUFFER CANNOT BE UNSTABLE, however heavily
            % it is offered: the buffer bounds the queue and the excess is blocked
            % or lost. rho = T/(c*rate) reaches exactly 1 at such a station -- that
            % is what a saturated server WITH a finite buffer looks like -- so
            % without this the queue length of an M/M/1/K in overload is reported
            % as Inf while the solver's own answer is the cap. An exact solver
            % escapes it only because its carried throughput lands a hair below the
            % service rate; the fluid answer sits exactly on it.
            bounded = false;
            if isfield(sn,'cap') && numel(sn.cap) >= i && isfinite(sn.cap(i))
                bounded = true;
            end
            % Only an OPEN class's classcap bounds the open queue. A closed
            % class's classcap is its chain population at every station, so
            % counting it made the rule skip every mixed model (chaos I21).
            if ~bounded && isfield(sn,'classcap') && size(sn.classcap,1) >= i
                bounded = any(isfinite(sn.classcap(i,openCls)));
            end
            if ~bounded && isfield(sn,'regionmembers') && ~isempty(sn.regionmembers)
                for f = 1:numel(sn.regionmembers)
                    if ~isempty(sn.regionmembers{f}) && numel(sn.regionmembers{f}) >= i ...
                            && sn.regionmembers{f}(i)
                        bounded = true;
                        break
                    end
                end
            end
            if bounded
                continue
            end
            % A STATION CUSTOMERS ABANDON CANNOT BE UNSTABLE EITHER, and for the
            % same reason: reneging bounds the queue however heavily it is
            % offered, the excess leaving instead of accumulating. rho =
            % T/(c*rate) reaches exactly 1 there -- that is what a saturated
            % server WITH abandonment looks like -- so without this the Erlang A
            % queue length that qsys_erlanga and qsys_ggisgi_fluid compute
            % exactly would be overwritten with Inf.
            if isfield(sn,'impatienceClass') && ~isempty(sn.impatienceClass) ...
                    && size(sn.impatienceClass,1) >= i ...
                    && any(sn.impatienceClass(i,:) == ImpatienceType.RENEGING)
                continue
            end
            % A load-dependent station serves faster than its nominal rate;
            % without the peak scaling the test reads the rate at population
            % one and calls a stable station saturated (e.g. the discrete-time
            % p(n)=p*min(n,s) server of Daduna's example 2.10).
            lldpeak = 1;
            if isfield(sn,'lldscaling') && ~isempty(sn.lldscaling) && size(sn.lldscaling,1) >= i
                row = sn.lldscaling(i,:);
                row = row(isfinite(row) & row > 0);
                if ~isempty(row)
                    lldpeak = max(row);
                end
            end
            rho = zeros(1,size(UNclass,2));
            for r = 1:size(UNclass,2)
                if sn.rates(i,r) > 0 && TNclass(i,r) > 0
                    rho(r) = TNclass(i,r) / (c * lldpeak * serviceJobRate(self, sn, i, r));
                end
            end
            rhoOpen = sum(rho(openCls));
            rhoTot = sum(rho);
            if rhoOpen >= 1 && rhoTot > 0
                anyUnstable = true;
                satSt(i) = true;
                % Station total capped to 1.0, all of it carried by the open
                % classes: a closed class gets the capacity they leave, none.
                UNclass(i,:) = 0;
                UNclass(i,openCls) = rho(openCls) / rhoOpen;
                % Saturated station: QLen/RespT/ResidT Inf for open classes
                % (ResidT since 2026-11-29: the pre-saturation RN*V it kept
                % was whatever iterate the analyzer stopped on).
                % see _kb/06-solver-catalog.md for rationale
                if ~isempty(RNclass)
                    RNclass(i,openCls) = Inf;
                end
                if ~isempty(WNclass)
                    WNclass(i,openCls) = Inf;
                end
                if ~isempty(QNclass)
                    QNclass(i,openCls) = Inf;
                end
            end
        end
    end
    if anyUnstable && ~all(openCls)
        % A CLOSED CHAIN GETS NO CAPACITY AT A SATURATED STATION (chaos I21,
        % I22; decided 2026-11-29). The open classes there already offer at
        % least the whole server, so a closed job that reaches it is never
        % served: the chain's throughput is 0 everywhere and its population
        % ends up at the saturated stations it visits, split by visit ratio
        % when there are several. Residence there is Inf, elsewhere 0. This is
        % a post-processing rule, as the open-class one is, so every analyzer
        % gets the same answer whatever its own mixed decomposition did past
        % rho_open = 1 (Bruell-Balbo-Afshari presumes rho_open < 1).
        for c = 1:sn.nchains
            inchain = find(sn.chains(c,:));
            if any(openCls(inchain))
                continue
            end
            Vsat = zeros(size(UNclass,1), numel(inchain));
            for i = find(satSt).'
                Vsat(i,:) = sn.visits{c}(sn.stationToStateful(i), inchain);
            end
            if ~any(Vsat(:) > 0)
                continue
            end
            stuck = Vsat > 0;
            TNclass(:,inchain) = 0;
            UNclass(:,inchain) = 0;
            if ~isempty(ANclass)
                ANclass(:,inchain) = 0;
            end
            if ~isempty(QNclass)
                QNclass(:,inchain) = sum(sn.njobs(inchain)) * Vsat / sum(Vsat(:));
            end
            infAt = zeros(size(Vsat));
            infAt(stuck) = Inf;
            if ~isempty(RNclass)
                RNclass(:,inchain) = infAt;
            end
            if ~isempty(WNclass)
                WNclass(:,inchain) = infAt;
            end
        end
    end
    if anyUnstable
        % This post-processing belongs to the run, so it speaks at the run's own
        % verbosity, as the analyzer did under NetworkSolver's pushVerbose. Emitted
        % at the session level instead, it reached the console from every inner
        % solver a metasolver or optimizer had made silent (opt_server_sizing).
        verboseGuard = GlobalConstants.pushVerbose(self.options.verbose); %#ok<NASGU>
        line_warning(mfilename,'The model has unstable queues (utilization >= 1); station utilization is reported capped at 1.0, queue length and response time as Inf.\n')
    end
end
end

function outData = filterMetric(handle, metric, zeroMask, sn, K, M, unmeasured)
% post-process Avg measure. UNMEASURED (optional, M x K logical) marks cells a
% solver left NaN on purpose (SolverJMT's recurrence test on a recurrent closed
% class): they stay NaN instead of being zeroed as disabled handles.
outData = zeros(M, K);
for k = 1:K
    for i = 1:M
        if ~handle{i,k}.disabled && ~isempty(metric)
            outData(i,k) = metric(i,k);
        else
            outData(i,k) = NaN;
        end
    end
end

% NaN values indicate that a metric is disabled
outData(isnan(outData)) = 0;
% set to zero entries associated to immediate transitions
outData(zeroMask) = 0;
% round to zero numerical perturbations
outData(outData < GlobalConstants.FineTol) = 0;

% Zero metrics for unreachable classes, but trust the simulation for
% fork-join, cache, spawn-fed and SPN models where the routing-based visit
% equations do not apply. see _kb/06-solver-catalog.md for rationale
hasForkJoin = any(sn.nodetype == NodeType.Fork) && any(sn.nodetype == NodeType.Join);
hasSPN = any(sn.nodetype == NodeType.Place) || any(sn.nodetype == NodeType.Transition);
hasCache = any(sn.nodetype == NodeType.Cache);

spawnFedChain = false(sn.nchains, 1);
if isfield(sn, 'classspawn') && ~isempty(sn.classspawn)
    for k2 = 1:min(K, length(sn.classspawn))
        sc2 = sn.classspawn(k2);
        if sc2 >= 0 && sc2 < K
            spawnFedChain(sn.chains(:, sc2+1) > 0) = true;
        end
    end
end

if sn.nchains > 0 && ~hasSPN  % Only check reachability if chains are defined and not SPN
    for k = 1:K
        c = sn.chains(:, k)>0;
        if any(c)  % Only check if class k belongs to a chain
            for i = 1:M
                if sn.visits{c}(sn.stationToStateful(i),k) == 0
                    % For fork-join models, don't zero out if the metric has a non-zero value
                    % from simulation - the visits calculation doesn't capture fork-join semantics
                    % where Join outputs the parent class
                    if (hasForkJoin || hasCache || any(spawnFedChain(c))) && ~isempty(metric) && metric(i,k) > GlobalConstants.FineTol
                        continue; % Trust the simulation result
                    end
                    outData(i,k) = 0;
                end
            end
        end
    end
end

% A deliberate NaN survives everything above: it is an unconverged estimate,
% not a disabled metric, and a 0 there reads as an empty station.
if nargin >= 7 && ~isempty(unmeasured) && ~isempty(metric)
    for k = 1:K
        for i = 1:M
            if unmeasured(i,k) && isnan(metric(i,k)) && ~handle{i,k}.disabled
                outData(i,k) = NaN;
            end
        end
    end
end
end

function rate = serviceJobRate(self, sn, i, r)
% Jobs completed per unit busy time at station i for class r. For a BULK
% server (a BMAP service, D0 plus one block D_b per batch size b) sn.rates is
% the EVENT rate, while throughput counts jobs: reading it called a stable
% bulk server saturated and overwrote its queue length with Inf. The job rate
% is pi * sum_b b*D_b * e, pi the stationary vector of sum_b D_b.
rate = sn.rates(i,r);
if ~isfield(sn,'procid') || sn.procid(i,r) ~= ProcessType.BMAP
    return
end
% BMAP.process is the MarkedMAP layout {D0, D1_total, D_1, ..., D_B}; the
% struct may not carry it for a bulk server, so the station's own BMAP is read
D = {};
if iscell(sn.proc) && numel(sn.proc) >= i && iscell(sn.proc{i}) && numel(sn.proc{i}) >= r
    D = sn.proc{i}{r};
end
if (~iscell(D) || numel(D) < 3) && isa(self.model, 'Network')
    st = self.model.stations{i};
    if isa(st, 'ServiceStation') && numel(st.server.serviceProcess) >= r ...
            && ~isempty(st.server.serviceProcess{r}) && isa(st.server.serviceProcess{r}{end}, 'BMAP')
        D = st.server.serviceProcess{r}{end}.getProcess();
    end
end
if ~iscell(D) || numel(D) < 3
    return
end
Q = D{1} + D{2};
jobs = zeros(size(D{1}));
for b = 1:numel(D)-2
    jobs = jobs + b * D{2+b};
end
n = size(Q,1);
pie = [Q.'; ones(1,n)] \ [zeros(n,1); 1];
rate = pie.' * jobs * ones(n,1);
end

function getAvgZeroCapacity(self, sn, deadstat)
% Solve the model without the chains trapped at a zero-capacity station, whose
% jobs hold no other resource, then park each trapped population there.
model = self.model;
trapped = find(deadstat);
trappedCls = find(any(sn.chains(trapped,:), 1));
deadSt = unique(deadstat(trapped));
deadSt = deadSt(sn.nservers(deadSt) == 0); % a rate-zero station keeps its servers
pop = sn.njobs(trappedCls);
if numel(trappedCls) == sn.nclasses
    Z = zeros(sn.nstations, sn.nclasses);
    self.setAvgResults(Z, Z, Z, Z, Z, Z, zeros(1,sn.nclasses), zeros(1,sn.nclasses), 0, self.options.method, 0);
else
    restore = onCleanup(@() local_restore(model, trappedCls, pop, deadSt));
    for r = trappedCls
        model.classes{r}.setPopulation(0);
    end
    for i = deadSt
        model.stations{i}.setNumberOfServers(1); % no remaining chain visits it
    end
    model.resetStruct();
    if self.needsMapEnv(self.options)
        self.mapEnvApprox(self.options);
    else
        runAnalyzer(self);
    end
    clear restore
end
Avg = self.result.Avg;
for c = trapped
    i = deadstat(c);
    inchain = find(sn.chains(c,:));
    v = sn.visits{c}(sn.stationToStateful(i), inchain);
    for f = {'Q','U','T','A','R','W'}
        if isfield(Avg, f{1}) && ~isempty(Avg.(f{1}))
            Avg.(f{1})(:, inchain) = 0;
        end
    end
    Avg.Q(i, inchain) = sum(sn.njobs(inchain)) * v / sum(v);
    Avg.R(i, inchain(v > 0)) = Inf;
    if isfield(Avg, 'W') && ~isempty(Avg.W)
        Avg.W(i, inchain(v > 0)) = Inf;
    end
    if numel(Avg.X) == sn.nclasses
        Avg.X(inchain) = 0;
        Avg.C(inchain) = Inf;
    elseif numel(Avg.X) == sn.nchains
        Avg.X(c) = 0;
        Avg.C(c) = Inf;
    end
end
self.result.Avg = Avg;
end

function local_restore(model, trappedCls, pop, deadSt)
for k = 1:numel(trappedCls)
    model.classes{trappedCls(k)}.setPopulation(pop(k));
end
for i = deadSt
    model.stations{i}.setNumberOfServers(0);
end
model.resetStruct();
end
