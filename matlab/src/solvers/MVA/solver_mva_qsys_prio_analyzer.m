function [Q,U,R,T,C,X,lG,runtime,totiter,actualmethod] = solver_mva_qsys_prio_analyzer(sn, options)
% [Q,U,R,T,C,X,LG,RUNTIME,ITER,ACTUALMETHOD] = SOLVER_MVA_QSYS_PRIO_ANALYZER(SN, OPTIONS)
%
% Exact priority analyzer for a single open queue with Poisson per-class
% arrivals, in the variant SolverMVA.qsysPrioVariant names: the Cobham formula
% for HOL M/G/1 (qsys_mg1_prio), the preemptive-resume M/G/1 formula
% (qsys_mg1_prio_pr) and HOL M/M/c with a common service rate (qsys_mmc_prio),
% instead of the AMVA shadow-server approximation.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

T0 = tic;
totiter = 0;
lG = 0;
actualmethod = SolverMVA.qsysPrioVariant(sn); % reported in the solver banner
if isempty(actualmethod)
    line_error('LINE:unsupported:Structure', mfilename, 'no exact priority closed form for this model');
end
K = sn.nclasses;
M = sn.nstations;

Q = zeros(M,K); U = zeros(M,K);
R = zeros(M,K); T = zeros(M,K);
C = zeros(M,K); X = zeros(1,K);

source_ist = sn.nodeToStation(sn.nodetype == NodeType.Source);
queue_ist = sn.nodeToStation(sn.nodetype == NodeType.Queue);

% Order classes by priority (lowest value = highest priority, stable)
[~, order] = sort(sn.classprio(:)', 'ascend');

lambdaOrd = sn.rates(source_ist, order);
muOrd = sn.rates(queue_ist, order);
scvOrd = sn.scv(queue_ist, order);
scvOrd(~isfinite(scvOrd) | scvOrd <= 0) = 1;
csOrd = sqrt(scvOrd);

act = lambdaOrd > 0 & isfinite(muOrd);
W = zeros(1, K);
switch actualmethod
    case 'mg1.prio'
        W(act) = qsys_mg1_prio(lambdaOrd(act), muOrd(act), csOrd(act));
    case 'mg1.prio.pr'
        W(act) = qsys_mg1_prio_pr(lambdaOrd(act), muOrd(act), csOrd(act));
    case 'mmc.prio'
        muAct = muOrd(act);
        W(act) = qsys_mmc_prio(lambdaOrd(act), muAct(1), sn.nservers(queue_ist));
end

for j = 1:K
    r = order(j);
    lam = lambdaOrd(j);
    if lam <= 0 || ~isfinite(muOrd(j))
        continue
    end
    R(queue_ist, r) = W(j);
    C(queue_ist, r) = W(j);
    X(r) = lam;
    U(queue_ist, r) = lam / muOrd(j) / sn.nservers(queue_ist);
    T(queue_ist, r) = lam;
    Q(queue_ist, r) = lam * W(j);
    T(source_ist, r) = lam;
end

runtime = toc(T0);
end
