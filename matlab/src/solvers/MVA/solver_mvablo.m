function [Q,U,R,T,C,X,lG,iter,converged] = solver_mvablo(sn, options)
% [Q,U,R,T,C,X,LG,ITER,CONVERGED] = SOLVER_MVABLO(SN, OPTIONS)
%
% MVABLO handler: Akyildiz's approximate MVA for closed networks with
% Blocking-After-Service (BAS) blocking, via pfqn_mvablo.
%
% The model must pass mvablo_scope_reason (closed, single class, single-server
% FCFS exponential queues and INF delays, BAS on every binding buffer).
%
% Results are the paper's: QLen is the mean number k_i of eq. (3) and RespT
% the residence time t_i per visit, blocking time included, so QLen = Tput *
% RespT. The paper counts a blocked job at the station holding it, whereas
% LINE's CTMC, JMT and LDES count it at the full DESTINATION (BUG-82). The
% per-visit blocking times BT are NOT moved across to the destination: they
% grow with the population as a calibration device (BT reaches 10 at the
% paper's own K=27 example) and do not measure the blocked population, so the
% move made QLen worse against the CTMC, not better. Util = Tput * S excludes
% blocked time, as LINE's does.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lG = NaN;
[reason, kind] = mvablo_scope_reason(sn);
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

[Xs,Qs,Us,Rs,~,iter,converged] = pfqn_mvablo(N, S, P, K, isdelay, options.tol, options.iter_max);
if ~converged
    line_warning(mfilename, sprintf(['MVABLO exhausted iter_max=%d passes at one population ' ...
        'without meeting every capacity (the deadlock outcome of the paper); results are not converged.'], ...
        options.iter_max));
end

Q = Qs;
T = Xs;
U = Us;
R = Rs;
X = T(sn.refstat(1));
C = N / X;
end
