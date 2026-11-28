function [W, Wq, U, Q, res] = qsys_mg1_exceptional(lambda, mu, cs, muf, csf)
% QSYS_MG1_EXCEPTIONAL Exact mean analysis of the M/G/1 queue with an exceptional first customer.
%
% [W, WQ, U, Q, RES] = QSYS_MG1_EXCEPTIONAL(LAMBDA, MU, CS, MUF, CSF)
%
% FCFS single server with Poisson arrivals (rate LAMBDA). The customer that
% starts a busy period has service B_f with rate MUF and coefficient of
% variation CSF; every other customer has service B with rate MU and
% coefficient of variation CS. With E[R] = E[B^2]/(2E[B]) and
% E[R_f] = E[B_f^2]/(2E[B_f]), the fraction of customers that find the
% system empty is x = (1 - LAMBDA E[B]) / (1 + LAMBDA E[B_f] - LAMBDA E[B]),
% rho_f = LAMBDA x E[B_f], rho = LAMBDA (1-x) E[B], and
%
%   Wq = (rho_f E[R_f] + rho E[R]) / (1 - LAMBDA E[B]),
%   W  = Wq + x E[B_f] + (1-x) E[B].
%
% Stability requires LAMBDA E[B] < 1. Setup times U are the special case
% B_f = U + B.
%
% Outputs:
%   W   - mean response time
%   Wq  - mean waiting time
%   U   - fraction of time the server is busy, rho_f + rho
%   Q   - mean number in system, LAMBDA*W
%   RES - struct with probEmpty (x), rhoFirst (rho_f), rhoOther (rho),
%         meanQueueLengthQ, analyzer
%
% Reference: I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015,
% Sec. 10.3.
%
% See also QSYS_MG1, QSYS_MG1_SETUP
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if any(~cellfun(@(v) isscalar(v) && isnumeric(v), {lambda, mu, cs, muf, csf})) || ...
        lambda <= 0 || mu <= 0 || muf <= 0 || cs < 0 || csf < 0
    line_error('LINE:input:Argument', mfilename, 'lambda, mu, muf must be positive scalars and cs, csf non-negative');
end
EB = 1/mu; EB2 = (1 + cs^2)/mu^2;
EBf = 1/muf; EBf2 = (1 + csf^2)/muf^2;
if lambda*EB >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: lambda E[B] = %g >= 1', lambda*EB));
end
x = (1 - lambda*EB) / (1 + lambda*EBf - lambda*EB);
rhof = lambda * x * EBf;
rho = lambda * (1 - x) * EB;
Wq = (rhof * EBf2/(2*EBf) + rho * EB2/(2*EB)) / (1 - lambda*EB);
W = Wq + x*EBf + (1 - x)*EB;
U = rhof + rho;
Q = lambda * W;
if nargout > 4
    res = struct('meanWaitingTime', Wq, 'meanSojournTime', W, 'meanQueueLength', Q, ...
        'meanQueueLengthQ', lambda*Wq, 'utilization', U, 'probEmpty', x, ...
        'rhoFirst', rhof, 'rhoOther', rho, 'analyzer', 'exact:M/G/1-exceptional');
end
end
