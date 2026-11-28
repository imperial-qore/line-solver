function [Tard, SysTard] = solver_mva_qsys_prio_tardiness(sn, actualmethod)
% [TARD, SYSTARD] = SOLVER_MVA_QSYS_PRIO_TARDINESS(SN, ACTUALMETHOD)
%
% Exact per-class expected tardiness E[(T_r - D_r)^+] of the single open
% priority queue that SOLVER_MVA_QSYS_PRIO_ANALYZER solved, where D_r is the
% class deadline sn.classdeadline(r). It applies when every active class has
% exponential service at one common rate, the M/M/c setting of
% QSYS_MMC_PRIO_TARDINESS (Hafizoglu, Gel and Keskinocak 2013):
%   'mmc.prio'    HOL with C servers,
%   'mg1.prio'    HOL with one server,
%   'mg1.prio.pr' preemptive resume with one server.
% TARD is stations x classes with the queue row filled, SYSTARD is 1 x
% classes and equals that row (the queue is the only station a job visits).
% Both are empty when no class has a finite deadline or the service is not
% exponential with a common rate; a class without a deadline gets 0.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Tard = [];
SysTard = [];
K = sn.nclasses;
if ~isfield(sn, 'classdeadline') || isempty(sn.classdeadline)
    return
end
deadline = reshape(sn.classdeadline, 1, []);
if numel(deadline) ~= K || ~any(isfinite(deadline))
    return
end
switch actualmethod
    case {'mmc.prio', 'mg1.prio'}
        type = 'np';
    case 'mg1.prio.pr'
        type = 'pr';
    otherwise
        return
end
source_ist = sn.nodeToStation(sn.nodetype == NodeType.Source);
queue_ist = sn.nodeToStation(sn.nodetype == NodeType.Queue);
[~, order] = sort(sn.classprio(:)', 'ascend');
lambdaOrd = sn.rates(source_ist, order);
muOrd = sn.rates(queue_ist, order);
scvOrd = sn.scv(queue_ist, order);
act = lambdaOrd > 0 & isfinite(muOrd);
if ~any(act)
    return
end
muAct = muOrd(act);
if any(abs(scvOrd(act) - 1) > 1e-6) || any(abs(muAct - muAct(1)) > 1e-10 * muAct(1))
    return
end
dOrd = deadline(order);
TardOrd = zeros(1, K);
TardOrd(act) = qsys_mmc_prio_tardiness(lambdaOrd(act), muAct(1), sn.nservers(queue_ist), dOrd(act), type);
SysTard = zeros(1, K);
SysTard(order) = TardOrd;
Tard = zeros(sn.nstations, K);
Tard(queue_ist, :) = SysTard;
end
