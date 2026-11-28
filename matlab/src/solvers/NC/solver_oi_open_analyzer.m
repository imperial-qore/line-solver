function [QN,UN,RN,TN,CN,XN,lG,runtime,iter,actualmethod] = solver_oi_open_analyzer(sn, options)
% [QN,UN,RN,TN,CN,XN,LG,RUNTIME,ITER,ACTUALMETHOD] = SOLVER_OI_OPEN_ANALYZER(SN, OPTIONS)
%
% Exact analysis of an OPEN queueing network that mixes order-independent (OI)
% stations with BCMP product-form stations. Shared by SolverNC
% (solver_nc_oi_analyzer) and SolverMVA (solver_mva_oi_analyzer), since an open
% product-form network decomposes station by station and both solvers would
% otherwise carry the same code under two names.
%
% An OI queue is quasi-reversible (Berezner, Kriel, Krzesinski 1995), so with
% Poisson arrivals and Markov routing the joint law is the product of the
% isolated station marginals, each fed by its traffic-equation load
% lambda_ir = lambda_r * V(i,r):
%   - OI station: PFQN_OI_OPEN, exact (saturation recursion) or 'oi.trunc';
%   - INF: Poisson, Q_ir = lambda_ir / rate_ir;
%   - c-server PS / LCFS-PR / class-independent-rate FCFS / SIRO: the
%     load-dependent BCMP station with capacity min(k,c), i.e. the Erlang-C
%     total queue length split in proportion to the class loads rho_ir.
%
% An unstable station follows the getAvg instability convention (open-class
% QN/RN Inf, UN split to a station total of 1, TN untouched). OI stations are
% exempt from getAvg's own rho test, which reads sn.rates, the single-job rate
% mu([r]) of an OI station rather than its saturated rate, so the decision is
% taken here from the OI rate itself.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tstart = tic;
M = sn.nstations;
K = sn.nclasses;
if ~all(isinf(sn.njobs))
    line_error('LINE:unsupported:Structure', mfilename, ...
        'solver_oi_open_analyzer serves open networks only.');
end
oiReason = nc_oi_refusal(sn, 'oi');
if ~isempty(oiReason)
    line_error('LINE:unsupported:Structure', mfilename, oiReason);
end
[isLoss, qist] = sn_is_oi_loss(sn);
if isLoss
    [QN,UN,RN,TN,CN,XN,lG,runtime,iter,actualmethod] = oi_loss_station(sn, qist, tstart);
    return
end

% ---- per-class arrival rate and station traffic lambda_ir --------------------
[L, lam] = oi_open_traffic(sn);

QN = zeros(M, K);
UN = zeros(M, K);
TN = zeros(M, K);
RN = zeros(M, K);
lG = 0;
methods = {};
anyUnstable = false;
for ist = 1:M
    ind = sn.stationToNode(ist);
    TN(ist, :) = L(ist, :);
    if sn.nodetype(ind) == NodeType.Source
        continue
    end
    sv = sn.nservers(ist);
    if sn.sched(ist) == SchedStrategy.OI || sn.sched(ist) == SchedStrategy.PAS
        np = sn.nodeparam{ind};
        fun = np.svcRateFun;
        rate = @(n) fun(oi_microstate(n));
        [Q, Us, P0, stable, ~, meth] = pfqn_oi_open(L(ist, :), rate, options);
        methods{end+1} = meth; %#ok<AGROW>
        if ~isfinite(sv) || sv <= 0
            sv = 1;
        end
        if stable
            QN(ist, :) = Q;
            UN(ist, :) = Us / sv;
            lG = lG - log(P0);
        else
            anyUnstable = true;
            [QN(ist, :), UN(ist, :)] = oi_unstable_row(L(ist, :));
        end
    elseif sn.sched(ist) == SchedStrategy.INF
        rho = L(ist, :) ./ sn.rates(ist, :);
        rho(~isfinite(rho)) = 0;
        QN(ist, :) = rho;
        UN(ist, :) = rho;
        lG = lG + sum(rho);
    else
        % c-server BCMP station; class-independent FCFS/SIRO already gated.
        rho = L(ist, :) ./ sn.rates(ist, :);
        rho(~isfinite(rho) | L(ist, :) <= 0) = 0;
        a = sum(rho);
        if ~isfinite(sv) || sv <= 0
            sv = 1;
        end
        if a >= sv
            anyUnstable = true;
            [QN(ist, :), UN(ist, :)] = oi_unstable_row(rho);
            continue
        end
        [Ltot, P0] = oi_erlangc_len(a, sv);
        if a > 0
            QN(ist, :) = Ltot * rho / a;
        end
        UN(ist, :) = rho / sv;
        lG = lG - log(P0);
    end
end
for ist = 1:M
    for r = 1:K
        if TN(ist, r) > 0
            RN(ist, r) = QN(ist, r) / TN(ist, r);
        end
    end
end
if anyUnstable
    lG = Inf;
end
CN = RN;
XN = lam;
runtime = toc(tstart);
iter = 1;
if any(strcmp(methods, 'oi.trunc'))
    actualmethod = 'oi.trunc';
else
    actualmethod = 'oi';
end
end

function [QN,UN,RN,TN,CN,XN,lG,runtime,iter,actualmethod] = oi_loss_station(sn, qist, tstart)
% Isolated OI loss queue (SN_IS_OI_LOSS): QSYS_OI_LOSS on the station, offered
% traffic at the Source row, carried traffic at the queue (the M/M/1/K
% convention of SolverNC's mm1k.loss branch).
M = sn.nstations;
K = sn.nclasses;
src = sn.nodeToStation(sn.nodetype == NodeType.Source);
lam = sn.rates(src, :);
lam(~isfinite(lam) | lam < 0) = 0;
ind = sn.stationToNode(qist);
fun = sn.nodeparam{ind}.svcRateFun;
rate = @(n) fun(oi_microstate(n));
Kr = sn.classcap(qist, :);
[Q, Us, ~, Xadm, P0] = qsys_oi_loss(lam, rate, sn.cap(qist), Kr);
sv = sn.nservers(qist);
if ~isfinite(sv) || sv <= 0
    sv = 1;
end
QN = zeros(M, K); UN = QN; RN = QN; TN = QN;
QN(qist, :) = Q;
UN(qist, :) = Us / sv;
TN(qist, :) = Xadm;
TN(src, :) = lam;
for r = 1:K
    if Xadm(r) > 0
        RN(qist, r) = Q(r) / Xadm(r);
    end
end
CN = RN;
XN = Xadm;
lG = -log(P0);
runtime = toc(tstart);
iter = 1;
actualmethod = 'oi.loss';
end

function [q, u] = oi_unstable_row(load)
% getAvg instability convention: Inf queue length for the offered classes,
% utilization split to a station total of 1.
q = zeros(size(load));
q(load > 0) = Inf;
u = zeros(size(load));
if sum(load) > 0
    u = load / sum(load);
end
end

function [Ltot, P0] = oi_erlangc_len(a, c)
% Mean number in an M/M/c queue with offered load a < c, and P(empty).
k = 0:(c-1);
logterms = k * log(max(a, realmin)) - gammaln(k + 1);
lastlog = c * log(max(a, realmin)) - gammaln(c + 1) - log(1 - a / c);
mx = max([logterms, lastlog]);
S = sum(exp(logterms - mx)) + exp(lastlog - mx);
P0 = exp(-mx) / S;
PC = exp(lastlog - mx) / S;            % Erlang-C probability of waiting
Ltot = a + PC * (a / c) / (1 - a / c);
if a == 0
    Ltot = 0;
    P0 = 1;
end
end

function c = oi_microstate(n)
% Canonical ordered microstate holding n_r jobs of class r (1-based tags).
c = repelem(1:numel(n), round(n));
end
