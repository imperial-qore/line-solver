function [QN,UN,RN,TN,CN,XN,lG,runtime,iter,actualmethod] = solver_nc_oi_mixed(sn, options)
% [QN,UN,RN,TN,CN,XN,LG,RUNTIME,ITER,ACTUALMETHOD] = SOLVER_NC_OI_MIXED(SN, OPTIONS)
%
% Exact normalizing-constant analysis of a MIXED (open and closed) queueing
% network of order-independent (OI) and BCMP product-form stations. OI queues
% are quasi-reversible (Berezner, Kriel, Krzesinski 1995), so the joint law is
% a product of station factors f_i(c_i, o_i) over closed counts c and open
% counts o. Summing each factor over its open counts gives a closed-lattice
% station table
%
%   W_i(c) = sum_o f_i(c, o),
%
% after which the closed chains are analyzed by the lattice convolution of the
% closed analyzer, G = conv_i W_i over 0 <= c <= N:
%   - OI station: PFQN_OI_MIXED (open coordinates summed exactly by the
%     saturation recursion, closed coordinates kept on the lattice);
%   - INF: the open classes are independent Poisson counts, so the closed
%     table is the multinomial delay factor prod_r Z_r^{c_r}/c_r!;
%   - c-server BCMP queue (PS, LCFS-PR, class-independent FCFS/SIRO): the
%     load-dependent factor (|c|+|o|)!/(prod c_r! prod o_s!) D^c rho^o /
%     prod_{j<=|c|+|o|} min(j, c_srv), summed over o in closed form per |o|;
%     the series is geometric with ratio rho_open/c_srv beyond c_srv and is
%     summed to machine precision.
% Per-class means then follow from the station's mean-weight tables H_i and the
% complement G_{-i} = conv_{j ~= i} W_j:
%   E[n_ir] = sum_c H_ir(c) G_{-i}(N - c) / G(N),
% for closed and open classes alike, and closed throughputs are
% X_r = G(N - e_r)/G(N). Open throughputs are lambda_s V_is.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tstart = tic;
oiReason = nc_oi_refusal(sn, 'oi');
if ~isempty(oiReason)
    line_error('LINE:unsupported:Structure', mfilename, oiReason);
end
M = sn.nstations;
K = sn.nclasses;
isOpen = isinf(sn.njobs(:)');
Nfull = sn.njobs(:)';
closedIdx = find(~isOpen);
Nc = round(Nfull(closedIdx));
dimsC = Nc + 1;
ncl = prod(dimsC);
strC = [1, cumprod(dimsC(1:end-1))];
cnt = zeros(ncl, numel(closedIdx));
lin0 = (0:ncl-1)';
for a = 1:numel(closedIdx)
    cnt(:, a) = mod(floor(lin0 / strC(a)), dimsC(a));
end

% ---- visits normalized to each class's reference station; open lambda ------
V = zeros(M, K);
lam = zeros(1, K);
for r = 1:K
    ref = sn.refstat(r);
    c = find(sn.chains(:, r));
    vis = sn.visits{c};
    for ist = 1:M
        V(ist, r) = vis(sn.stationToStateful(ist), r);
    end
    if V(ref, r) > 0
        V(:, r) = V(:, r) / V(ref, r);
    end
    if isOpen(r)
        lam(r) = sn.rates(ref, r);
        if ~isfinite(lam(r)) || lam(r) < 0
            lam(r) = 0;
        end
    end
end
ST = 1 ./ sn.rates;
ST(~isfinite(ST)) = 0;

% ---- station tables over the closed lattice ---------------------------------
Wt = cell(1, M);        % closed-lattice weight table
Ht = cell(1, M);        % (ncl x K) mean weights, [] when computed otherwise
St = cell(1, M);        % (ncl x K) in-service weights (OI only)
kind = zeros(1, M);     % 0 source, 1 INF, 2 OI, 3 BCMP queue
methods = {};
anyUnstable = false;
unstableAt = false(1, M);
for ist = 1:M
    ind = sn.stationToNode(ist);
    if sn.nodetype(ind) == NodeType.Source
        kind(ist) = 0;
        Wt{ist} = oi_unit(ncl);
    elseif sn.sched(ist) == SchedStrategy.INF
        kind(ist) = 1;
        Z = V(ist, closedIdx) .* ST(ist, closedIdx);
        Wt{ist} = oi_delay_table(Z, cnt);
    elseif sn.sched(ist) == SchedStrategy.OI || sn.sched(ist) == SchedStrategy.PAS
        kind(ist) = 2;
        w = V(ist, :);
        w(isOpen) = lam(isOpen) .* V(ist, isOpen);
        fun = sn.nodeparam{ind}.svcRateFun;
        rate = @(n) fun(repelem(1:numel(n), round(n)));
        [Wi, Hi, Si, stable, ~, meth] = pfqn_oi_mixed(w, Nfull, rate, options);
        methods{end+1} = meth; %#ok<AGROW>
        if ~stable
            anyUnstable = true;
            unstableAt(ist) = true;
            Wt{ist} = oi_unit(ncl);
        else
            Wt{ist} = Wi;
            Ht{ist} = Hi;
            St{ist} = Si;
        end
    else
        kind(ist) = 3;
        csrv = sn.nservers(ist);
        if ~isfinite(csrv) || csrv <= 0
            csrv = 1;
        end
        D = V(ist, closedIdx) .* ST(ist, closedIdx);
        rhoO = zeros(1, K);
        rhoO(isOpen) = lam(isOpen) .* V(ist, isOpen) .* ST(ist, isOpen);
        [Wi, Hi, stable] = oi_bcmp_mixed_table(D, rhoO, csrv, cnt, closedIdx, K);
        if ~stable
            anyUnstable = true;
            unstableAt(ist) = true;
            Wt{ist} = oi_unit(ncl);
        else
            Wt{ist} = Wi;
            Ht{ist} = Hi;
        end
    end
end

% ---- network normalizing constant and closed throughputs -------------------
Gfull = oi_unit(ncl);
for ist = 1:M
    Gfull = oi_conv(Gfull, Wt{ist}, cnt, strC, ncl);
end
G = Gfull(ncl);
X = zeros(1, K);
X(isOpen) = lam(isOpen);
for a = 1:numel(closedIdx)
    if Nc(a) > 0
        X(closedIdx(a)) = Gfull(ncl - strC(a)) / G;
    end
end

% ---- per-station means via the complement convolution ----------------------
QN = zeros(M, K);
UN = zeros(M, K);
TN = V .* repmat(X, M, 1);
for ist = 1:M
    if kind(ist) == 0
        continue
    end
    if unstableAt(ist)
        load = TN(ist, :) .* ST(ist, :);
        QN(ist, isOpen & TN(ist, :) > 0) = Inf;
        if sum(load) > 0
            UN(ist, :) = load / sum(load);
        end
        continue
    end
    if kind(ist) == 1
        QN(ist, :) = TN(ist, :) .* ST(ist, :);
        UN(ist, :) = QN(ist, :);
        continue
    end
    Gm = oi_unit(ncl);
    for j = 1:M
        if j ~= ist
            Gm = oi_conv(Gm, Wt{j}, cnt, strC, ncl);
        end
    end
    Gflip = flipud(Gm);              % Gflip(lin(c)) = G_{-i}(N - c)
    QN(ist, :) = (Ht{ist}' * Gflip)' / G;
    csrv = sn.nservers(ist);
    if ~isfinite(csrv) || csrv <= 0
        csrv = 1;
    end
    if kind(ist) == 2
        UN(ist, :) = (St{ist}' * Gflip)' / G / csrv;
    else
        UN(ist, :) = TN(ist, :) .* ST(ist, :) / csrv;
    end
end
RN = zeros(M, K);
for ist = 1:M
    for r = 1:K
        if TN(ist, r) > 0
            RN(ist, r) = QN(ist, r) / TN(ist, r);
        end
    end
end
CN = RN;
XN = X;
lG = log(G);
if anyUnstable
    lG = Inf;
end
runtime = toc(tstart);
iter = 1;
if any(strcmp(methods, 'oi.trunc'))
    actualmethod = 'oi.trunc';
else
    actualmethod = 'oi';
end
end

% ==========================================================================
function u = oi_unit(ncl)
u = zeros(ncl, 1);
u(1) = 1;
end

function W = oi_delay_table(Z, cnt)
ncl = size(cnt, 1);
W = zeros(ncl, 1);
for k = 1:ncl
    c = cnt(k, :);
    ok = all(Z(c > 0) > 0);
    if ok
        W(k) = exp(sum(c(c > 0) .* log(Z(c > 0)) - gammaln(c(c > 0) + 1)));
    end
end
end

function [W, H, stable] = oi_bcmp_mixed_table(D, rhoO, csrv, cnt, closedIdx, K)
% Closed-lattice table of a c-server BCMP queue carrying open load rhoO.
ncl = size(cnt, 1);
W = zeros(ncl, 1);
H = zeros(ncl, K);
ro = sum(rhoO);
stable = ro < csrv;
if ~stable
    return
end
for k = 1:ncl
    c = cnt(k, :);
    n = sum(c);
    if any(c > 0 & D <= 0)
        continue
    end
    logb = gammaln(n + 1) + sum(c(c > 0) .* log(D(c > 0)) - gammaln(c(c > 0) + 1));
    for j = 1:n
        logb = logb - log(min(j, csrv));
    end
    % series over the open total kk: t_kk = C(n+kk,kk) ro^kk / prod_{j=n+1}^{n+kk} min(j,csrv)
    s0 = 1; s1 = 0; t = 1; kk = 0;
    if ro > 0
        while true
            t = t * (n + kk + 1) / (kk + 1) * ro / min(n + kk + 1, csrv);
            kk = kk + 1;
            s0 = s0 + t;
            s1 = s1 + kk * t;
            if kk > csrv && t < 1e-17 * s0 && kk * t < 1e-17 * max(s1, realmin)
                break
            end
        end
    end
    base = exp(logb);
    W(k) = base * s0;
    H(k, closedIdx) = c * W(k);
    if ro > 0
        H(k, :) = H(k, :) + base * s1 * rhoO / ro .* (rhoO > 0);
    end
end
end

function Cv = oi_conv(Av, Bv, cnt, strC, ncl)
% Lattice convolution Cv(m) = sum_{0<=a<=m} Av(a) Bv(m-a) over the closed box.
Cv = zeros(ncl, 1);
for i = 1:ncl
    if Av(i) == 0
        continue
    end
    a = cnt(i, :);
    for j = 1:ncl
        if Bv(j) == 0
            continue
        end
        m = a + cnt(j, :);
        if all(m <= cnt(ncl, :))
            Cv(1 + sum(m .* strC)) = Cv(1 + sum(m .* strC)) + Av(i) * Bv(j);
        end
    end
end
end
