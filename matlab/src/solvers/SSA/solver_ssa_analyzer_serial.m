function [XN,UN,QN,RN,TN,CN,tranSysState,tranSync,sn,StartN,PreemptN,tranStartTag,tranPreemptTag,batchStats]=solver_ssa_analyzer_serial(sn, init_state, options, isHashed)
% [XN,UN,QN,RN,TN,CN,TRANSYSSTATE,TRANSYNC,SN,STARTN,PREEMPTN,TRANSTARTTAG,TRANPREEMPTTAG]=SOLVER_SSA_ANALYZER_SERIAL(SN, OPTIONS)
%
% STARTN and PREEMPTN are the (station x class) service-start and preemption
% rates, estimated exactly as TN is: the time average of the rate the enabled
% transitions carry. TRANSTARTTAG/TRANPREEMPTTAG are the per-step tags of the
% sampled path, used by @SolverSSA/sample.m to emit START and PREEMPT events.
%
% BATCHSTATS holds the per-batch QN/UN/TN/RN (B x M x K) of the batch-means
% confidence intervals, or [] when options.confint is off or the path is too
% short; SSA_BATCH_CI turns it into half-widths.

M = sn.nstations;    %number of stations
K = sn.nclasses;    %number of classes

% istSpaceShift = zeros(1,M);
% for i=1:M
%     if i==1
%         istSpaceShift(i) = 0;
%     else
%         istSpaceShift(i) = istSpaceShift(i-1) + size(sn.space{i-1},2);
%     end
% end

S = sn.nservers;
NK = sn.njobs';  % initial population per class
sched = sn.sched;
Tstart = tic;

PH = sn.proc;
tranSysState = [];
tranSync = [];

XN = NaN*zeros(1,K);
UN = NaN*zeros(M,K);
QN = NaN*zeros(M,K);
RN = NaN*zeros(M,K);
TN = NaN*zeros(M,K);
CN = NaN*zeros(1,K);


if isfield(options,'config') && isfield(options.config,'eventcache')
    eventCache = EventCache.create(options.config.eventcache, sn);
else
    eventCache = EventCache.create(false, sn);
end

% see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
userCap = sn.cap;
userClasscap = sn.classcap;
[probSysState,StateSpaceAggr,arvRates,depRates,tranSysState,tranSync,~,dlyRates,startRates,preemptRates,tranStartTag,tranPreemptTag,tranStateIdx] = solver_ssa(sn, init_state, options, eventCache);
%%
% Every estimator below is a time average over the path: linear in the state
% distribution PROBSYSSTATE and in the trajectory weights, so the batch means
% re-run the same function on each stretch of the path (ssa_serial_batches).
[XN,UN,QN,TN,StartN,PreemptN,QNheld] = ssa_serial_point(sn, probSysState, ...
    StateSpaceAggr, arvRates, depRates, startRates, preemptRates, tranSysState, ...
    userCap, userClasscap);

for k=1:K
    for ist=1:M
        if TN(ist,k)>0
            RN(ist,k) = (QN(ist,k)-QNheld(ist,k))./TN(ist,k);
        else
            RN(ist,k)=0;
        end
    end
    CN(k) = NK(k)./XN(k);
end
batchStats = [];
if Solver.parseConfInt(options.confint)
    batchStats = ssa_serial_batches(sn, tranStateIdx, StateSpaceAggr, arvRates, ...
        depRates, startRates, preemptRates, tranSysState, userCap, userClasscap);
end
%%

% now update the routing probabilities in nodes with state-dependent routing
TNcache = zeros(sn.nstateful, K);
XNcache = zeros(sn.nstateful, K);
DNcache = zeros(sn.nstateful, K);
for k=1:K
    for isf=1:sn.nstateful
        if sn.nodetype(sn.statefulToNode(isf)) == NodeType.Cache % nodetype is node-indexed
            TNcache(isf,k) = probSysState*depRates(:,isf,k);
            XNcache(isf,k) = probSysState*arvRates(:,isf,k);
            if ~isempty(dlyRates)
                DNcache(isf,k) = probSysState*dlyRates(:,isf,k);
            end
        end
    end
end

% see _kb/09-ldes-and-cache.md for rationale (SSA cache hit/miss accounting)
retrievalLatencyWarned = false;
for k=1:K
    for isf=1:sn.nstateful
        if sn.nodetype(sn.statefulToNode(isf)) == NodeType.Cache
            ind = sn.statefulToNode(isf);
            np = sn.nodeparam{ind};
            if length(np.hitclass)>=k
                h = np.hitclass(k);
                m = np.missclass(k);
                if h>0 && m>0
                    tot = sum(TNcache(isf,[h,m]));
                    % The hit-class departure rate already contains the released
                    % delayed hits: a request merged onto an in-flight fetch is
                    % released in the hit class when the fetch completes. Carve
                    % them out rather than adding a fourth share.
                    dly = DNcache(isf,k);
                    sn.nodeparam{ind}.actualhitprob(k) = max(TNcache(isf,h)-dly,0)/tot;
                    sn.nodeparam{ind}.actualmissprob(k) = TNcache(isf,m)/tot;
                    if dly > 0
                        sn.nodeparam{ind}.actualdelayedhitprob(k) = dly/tot;
                    end
                else
                    sn.nodeparam{ind}.actualhitprob(k) = NaN;
                    sn.nodeparam{ind}.actualmissprob(k) = NaN;
                end

                % Retrieval-system expected latency (eq. latency tot), by
                % Little's law over the retrieval sub-system, the sample-path
                % twin of the exact reward solver_ctmc_analyzer reports:
                %
                %   Z_k = (inflight_k + d_k) / (hit_k + delayed_k + miss_k)
                %
                % inflight_k: the in-flight fetches of read class k, i.e. the
                % network population of its retrieval classes (QN). d_k: the
                % secondary requests merged onto them, the time average of
                % block B of the cache local state over the recorded path
                % (State.cacheRetrievalClassMap orders its columns; the block
                % trails the row). Denominator: the total read rate of class k,
                % the hit-class plus miss-class departure rate at the cache,
                % since delayed hits depart in the hit class; a hit waits zero.
                expectedLatency = NaN;
                if isfield(np, 'retrievalSystemQueueIndices') ...
                        && isKey(np.retrievalSystemQueueIndices, int32(k-1)) ...
                        && ~isempty(np.retrievalSystemQueueIndices{int32(k-1)})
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
                    elseif ~retrievalLatencyWarned
                        line_warning(mfilename, 'Cache receives no read requests; reporting NaN expected latency.');
                        retrievalLatencyWarned = true;
                    end
                end
                sn.nodeparam{ind}.actualresidt(k) = expectedLatency;
            end
        end
    end
end

QN(isnan(QN))=0;
CN(isnan(CN))=0;
RN(isnan(RN))=0;
UN(isnan(UN))=0;
XN(isnan(XN))=0;
TN(isnan(TN))=0;
end

function [XN,UN,QN,TN,StartN,PreemptN,QNheld] = ssa_serial_point(sn, probSysState, StateSpaceAggr, arvRates, depRates, startRates, preemptRates, tranSysState, userCap, userClasscap)
% Point estimates from the empirical state distribution PROBSYSSTATE and the
% trajectory TRANSYSSTATE it was measured on (the latter for the BAS-held and
% REPLY-held corrections). UN keeps NaN where a class has no service process.
M = sn.nstations;
K = sn.nclasses;
S = sn.nservers;
sched = sn.sched;
PH = sn.proc;
XN = NaN*zeros(1,K);
UN = NaN*zeros(M,K);
QN = NaN*zeros(M,K);
TN = NaN*zeros(M,K);
wset = 1:size(StateSpaceAggr,1);
StartN = zeros(M,K);
PreemptN = zeros(M,K);
for k=1:K
    refsf = sn.stationToStateful(sn.refstat(k));
    XN(k) = probSysState*depRates(wset,refsf,k);
end

% Global (Whittle) rate scaling: like cd/jd it rescales the service rate, so
% the peak it declares is what normalizes the utilization.
hasGd = isfield(sn,'gdscaling') && ~isempty(sn.gdscaling);
for ist=1:M
    isf = sn.stationToStateful(ist);
    for k=1:K
        TN(ist,k) = probSysState*depRates(wset,isf,k);
        QN(ist,k) = probSysState*StateSpaceAggr(wset,(ist-1)*K+k);
        % same time average as TN, over the derived tag rates
        StartN(ist,k) = probSysState*startRates(wset,isf,k);
        PreemptN(ist,k) = probSysState*preemptRates(wset,isf,k);
    end
    % see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
    canDropClass = isinf(sn.njobs(:)') & (isfinite(userCap(ist)) | isfinite(userClasscap(ist,:)));
    % A RENEGING job abandons without a service completion, so the offered load
    % overstates the work served (SolverCTMC: 0.8 against 0.595 on an M/M/1 with
    % Exp(0.5) patience); only the carried-load estimator holds.
    if isfield(sn,'impatienceClass') && ~isempty(sn.impatienceClass) && ist <= size(sn.impatienceClass,1)
        canDropClass = canDropClass | (sn.impatienceClass(ist,1:K) == ImpatienceType.RENEGING);
    end
    switch sched(ist)
        case SchedStrategy.INF
            for k=1:K
                if hasGd && ~isempty(PH{ist}{k}) && sn.gdscalingpeak(ist,k) > 0
                    % a global dependence re-times the think time too, so its declared peak
                    % normalizes the delay row as well (T*E[S]/peak, as SolverCTMC and LDES)
                    UN(ist,k) = TN(ist,k)*map_mean(PH{ist}{k})/sn.gdscalingpeak(ist,k);
                else
                    UN(ist,k) = QN(ist,k);
                end
            end
        case {SchedStrategy.PS, SchedStrategy.DPS, SchedStrategy.GPS, ...
              SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO, SchedStrategy.LPS}
            if isempty(sn.lldscaling) && isempty(sn.cdscaling) && isempty(sn.jdscaling) && ~hasGd
                for k=1:K
                    if ~isempty(PH{ist}{k})
                        if canDropClass(k)
                            UN(ist,k) = TN(ist,k)/sn.rates(ist,k)/S(ist);
                        else
                            UN(ist,k) = probSysState*arvRates(wset,isf,k)/sn.rates(ist,k)/S(ist);
                        end
                    end
                end
            else % lld/cd/ljd cases
                ind = sn.stationToNode(ist);
                % see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
                isCd = ~isempty(sn.cdscaling) && ist <= numel(sn.cdscaling) && ~isempty(sn.cdscaling{ist});
                isJd = ~isempty(sn.jdscaling) && ist <= numel(sn.jdscaling) && ~isempty(sn.jdscaling{ist});
                isGd = hasGd;
                ceff = S(ist);
                if ~isempty(sn.lldscaling) && ist <= size(sn.lldscaling,1)
                    ceff = max(ceff, max(sn.lldscaling(ist,:)));
                end
                for k=1:K
                    if ~isempty(PH{ist}{k})
                        if isCd || isJd || isGd
                            % effective peak = product of declared cd and jd peaks
                            cdiv = 1;
                            if isCd, cdiv = cdiv * sn.cdscalingpeak(ist,k); end
                            if isJd, cdiv = cdiv * sn.jdscalingpeak(ist,k); end
                            if isGd, cdiv = cdiv * sn.gdscalingpeak(ist,k); end
                        else
                            cdiv = ceff;
                        end
                        if cdiv > 0
                            UN(ist,k) = TN(ist,k)*map_mean(PH{ist}{k})/cdiv;
                        else
                            UN(ist,k) = 0;
                        end
                    end
                end
                %               UN(i,1:K) = 0;
                %                 for st = wset
                %                     [ni,nir] = State.toMarginal(sn, ind, StateSpace(st,(istSpaceShift(i)+1):(istSpaceShift(i)+size(sn.space{i},2))));
                %                     if ni>0
                %                         for k=1:K
                %                             UN(i,k) = UN(i,k) + probSysState(st)*nir(k)*sn.schedparam(i,k)/(nir*sn.schedparam(i,:)');
                %                         end
                %                     end
                %                 end
            end
        otherwise
            if isempty(sn.lldscaling) && isempty(sn.cdscaling) && isempty(sn.jdscaling) && ~hasGd
                for k=1:K
                    if ~isempty(PH{ist}{k})
                        if canDropClass(k)
                            UN(ist,k) = TN(ist,k)*map_mean(PH{ist}{k})/S(ist);
                        else
                            UN(ist,k) = probSysState*arvRates(wset,isf,k)*map_mean(PH{ist}{k})/S(ist);
                        end
                    end
                end
            else % lld/cd/ljd cases
                ind = sn.stationToNode(ist);
                % see _kb/06-solver-catalog.md for rationale (SSA utilization estimator)
                isCd = ~isempty(sn.cdscaling) && ist <= numel(sn.cdscaling) && ~isempty(sn.cdscaling{ist});
                isJd = ~isempty(sn.jdscaling) && ist <= numel(sn.jdscaling) && ~isempty(sn.jdscaling{ist});
                isGd = hasGd;
                ceff = S(ist);
                if ~isempty(sn.lldscaling) && ist <= size(sn.lldscaling,1)
                    ceff = max(ceff, max(sn.lldscaling(ist,:)));
                end
                for k=1:K
                    if ~isempty(PH{ist}{k})
                        if isCd || isJd || isGd
                            % effective peak = product of declared cd and jd peaks
                            cdiv = 1;
                            if isCd, cdiv = cdiv * sn.cdscalingpeak(ist,k); end
                            if isJd, cdiv = cdiv * sn.jdscalingpeak(ist,k); end
                            if isGd, cdiv = cdiv * sn.gdscalingpeak(ist,k); end
                        else
                            cdiv = ceff;
                        end
                        if cdiv > 0
                            UN(ist,k) = TN(ist,k)*map_mean(PH{ist}{k})/cdiv;
                        else
                            UN(ist,k) = 0;
                        end
                    end
                end
                %               UN(i,1:K) = 0;
                %                 for st = wset
                %                     [ni,~,sir] = State.toMarginal(sn, ind, StateSpace(st,(istSpaceShift(i)+1):(istSpaceShift(i)+size(sn.space{i},2))));
                %                     if ni>0
                %                         for k=1:K
                %                             UN(i,k) = UN(i,k) + probSysState(st)*sir(k)/S(i);
                %                         end
                %                     end
                %                 end
            end
    end
end

% True BAS (BUG-110): a completed job held by a blocking station counts at its
% destination, not where it is held, as in SolverCTMC; at an INF station the
% held job also stops counting as busy (UN = QN there).
[QNbasOut, QNbasIn] = ssa_bas_held(sn, tranSysState);
QN = QN - QNbasOut + QNbasIn;
isInfSt = (sched(:) == SchedStrategy.INF);
UN(isInfSt,:) = UN(isInfSt,:) - QNbasOut(isInfSt,:);

% Synchronous calls (REPLY signals): a blocked caller still HOLDS its server, so
% the held servers count in QLen and Util but not in RespT, as in SolverCTMC.
QNheld = ssa_reply_held(sn, tranSysState);
QN = QN + QNheld;
UN = UN + QNheld ./ repmat(S(:), 1, K);
end

function batchStats = ssa_serial_batches(sn, idx, StateSpaceAggr, arvRates, depRates, startRates, preemptRates, tranSysState, userCap, userClasscap)
% Batch means of the serial engine: the path (already past its warmup discard,
% see solver_ssa) is cut into ssa_batch_count() contiguous stretches of equal
% step count, each re-weighted into its own state distribution through the
% step-to-state map IDX and passed to SSA_SERIAL_POINT with its own slice of
% the trajectory. [] when a stretch would hold fewer than 10 steps.
batchStats = [];
M = sn.nstations;
K = sn.nclasses;
nRows = numel(idx);
B = ssa_batch_count();
L = floor(nRows / B);
if L < 10
    return
end
cumt = tranSysState{1}(:);
dt = [cumt(1); diff(cumt)];
nU = size(StateSpaceAggr, 1);
Qs = zeros(B, M, K); Us = Qs; Ts = Qs; Rs = Qs;
for b = 1:B
    if b < B
        rows = ((b-1)*L+1):(b*L);
    else
        rows = ((b-1)*L+1):nRows;
    end
    w = accumarray(idx(rows), dt(rows), [nU 1])';
    if sum(w) <= 0
        return
    end
    slice = tranSysState;
    slice{1} = cumsum(dt(rows));
    for j = 2:numel(slice)
        if ~isempty(slice{j})
            slice{j} = slice{j}(rows, :);
        end
    end
    [~,Ub,Qb,Tb,~,~,heldb] = ssa_serial_point(sn, w / sum(w), StateSpaceAggr, ...
        arvRates, depRates, startRates, preemptRates, slice, userCap, userClasscap);
    Qb(isnan(Qb)) = 0; Ub(isnan(Ub)) = 0; Tb(isnan(Tb)) = 0;
    Rb = zeros(M, K);
    pos = Tb > 0;
    Rb(pos) = (Qb(pos) - heldb(pos)) ./ Tb(pos);
    Qs(b,:,:) = Qb; Us(b,:,:) = Ub; Ts(b,:,:) = Tb; Rs(b,:,:) = Rb;
end
batchStats.Q = Qs; batchStats.U = Us; batchStats.T = Ts; batchStats.R = Rs;
end
