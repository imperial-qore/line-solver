function [Q,U,R,T,C,X,iter,fcr] = solver_oqnrc(sn, options)
% [Q,U,R,T,C,X,ITER,FCR] = SOLVER_OQNRC(SN, OPTIONS)
%
% OQNRC handler: approximate MVA of Buitenhek, van Houtum and Zijm (1997) for
% an open network whose stations sit in one finite capacity region, via
% pfqn_oqnrc. The model must pass oqnrc_scope_reason.
%
% Station rows follow the LINE FCR convention: a WAITQ arrival blocked at the
% region waits outside every station, so station QLen excludes it. FCR holds
% the region pseudo-row (one row, K columns): QNfcr = jobs in the region plus
% those waiting to enter it, TNfcr = carried throughput, RNfcr = QNfcr./TNfcr,
% DropRateNfcr = rate of lost arrivals (DROP rule).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[reason, kind, pool, Ncap, waitq] = oqnrc_scope_reason(sn);
if ~isempty(reason)
    line_error(['LINE:unsupported:' kind], mfilename, reason);
end

M = sn.nstations;
K = sn.nclasses;
issource = sn.nodetype(sn.stationToNode) == NodeType.Source;
src = find(issource, 1);
inner = find(~issource);

lambda = sn.rates(src, :);
lambda(isnan(lambda)) = 0;
% per-class arrival rates at each station, from the chain visits
A = zeros(M, K);
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    Vc = sn.visits{c};
    vref = sum(Vc(sn.stationToStateful(src), inchain));
    if vref <= 0
        continue
    end
    lamc = sum(lambda(inchain));
    for r = inchain
        A(:, r) = lamc * Vc(sn.stationToStateful(:), r) / vref;
    end
end
S = 1 ./ sn.rates;
S(~isfinite(S)) = 0;
SCV = sn.scv;
SCV(~isfinite(SCV)) = 1;
nservers = sn.nservers(:);
nservers(sn.sched == SchedStrategy.INF) = Inf;
isps = sn.sched(:) == SchedStrategy.PS;

[Qi,Ti,Ui,Ri,Xr,Qext,Ploss,iter] = pfqn_oqnrc(lambda, A(inner,:), S(inner,:), SCV(inner,:), ...
    nservers(inner), isps(inner), pool, Ncap, waitq, options.tol, options.iter_max);

Q = zeros(M, K); U = zeros(M, K); R = zeros(M, K); T = zeros(M, K);
Q(inner,:) = Qi; U(inner,:) = Ui; R(inner,:) = Ri; T(inner,:) = Ti;
T(src, :) = lambda;
X = zeros(1, sn.nchains);
C = zeros(1, sn.nchains);
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    X(c) = sum(Xr(inchain));
    if X(c) > 0
        C(c) = sum(sum(Q(:, inchain))) / X(c);
    end
end
fcr.QNfcr = sum(Qi, 1) + Qext;
fcr.TNfcr = Xr;
fcr.RNfcr = zeros(1, K);
fcr.RNfcr(Xr > 0) = fcr.QNfcr(Xr > 0) ./ Xr(Xr > 0);
fcr.DropRateNfcr = lambda .* Ploss;
fcr.Ploss = Ploss;
fcr.Qext = Qext;
end
