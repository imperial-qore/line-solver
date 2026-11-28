function J = dtmc_cesaro(P)
% J=DTMC_CESARO(P)
%
% Cesaro limit matrix J = lim_{N->inf} (1/N) sum_{k=0}^{N-1} P^k of a DTMC with
% transition matrix P, for ANY finite chain, periodic or reducible. The plain
% limit of P^n does not exist when a class is periodic; the Cesaro limit always
% does, and equals it whenever it exists. Row i of J is the long-run fraction of
% time spent in each state starting from state i, so pi0*J is the long-run
% distribution from the initial vector pi0. This is what DTMC_SOLVE_REDUCIBLE
% approximates by lumping SCCs, there without explicit treatment of periodic
% classes.
%
% J is computed as CTMC_CESARO(P - I): the Cesaro limit of P equals the limit of
% the uniformised process expm((P - I) t), both being the projector onto the
% null space of I - P along its range (Agaev and Chebotarev 2000, Sec. 8).
% See CTMC_CESARO for the construction.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

J = ctmc_cesaro(P);
end
