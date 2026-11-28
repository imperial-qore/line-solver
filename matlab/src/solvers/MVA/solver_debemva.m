function [Q,U,R,T,C,X,lG,iter,converged] = solver_debemva(sn, options)
% [Q,U,R,T,C,X,LG,ITER,CONVERGED] = SOLVER_DEBEMVA(SN, OPTIONS)
%
% debeMVA handler: de Nitto Persone and Di Lonardo's MVA-based approximation
% of closed networks with finite Blocking-After-Service buffers, via
% pfqn_debemva.
%
% The model must pass debemva_scope_reason (closed, single class, single-server
% FCFS exponential queues and delays of any distribution, BAS on every binding
% buffer).
%
% Results are the paper's: QLen is the mean number n_i after the last pass and
% RespT the residence time t_i per visit, blocking time included. The paper
% counts a blocked job at the station holding it, whereas LINE's CTMC, JMT and
% LDES count it at the full DESTINATION. Util = Tput * S excludes blocked time.
%
% The capacity test is strict (options.tol is not used): the paper's tables
% are reproduced only with n_i > B_i exactly. The pass budget per population
% is max(options.iter_max, 1e5), since the paper's own healthcare model needs
% about 4.2e4 passes at one population.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lG = NaN;
[reason, kind] = debemva_scope_reason(sn);
if ~isempty(reason)
    line_error(['LINE:unsupported:' kind], mfilename, reason);
end

M = sn.nstations;
isdelay = sn.sched(:) == SchedStrategy.INF;
S = 1 ./ sn.rates(:,1);
K = sn.cap(:);
K(isdelay) = Inf;
P = zeros(M,M);
for i = 1:M
    for j = 1:M
        P(i,j) = sn.rt(sn.stationToStateful(i), sn.stationToStateful(j));
    end
end
N = sn.nclosedjobs;

budget = max(options.iter_max, 1e5);
[Xs,Qs,Us,Rs,~,~,~,iter,converged] = pfqn_debemva(N, S, P, K, isdelay, 0, budget);
if ~converged
    line_warning(mfilename, sprintf(['debeMVA exhausted %d passes at one population without ' ...
        'meeting every capacity; results are not converged.'], budget));
end

Q = Qs;
T = Xs;
U = Us;
R = Rs;
X = T(sn.refstat(1));
C = N / X;
end
