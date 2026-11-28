function [W, rho, res] = qsys_mmc_prio(lambda, mu, c)
% QSYS_MMC_PRIO Exact analysis of the M/M/c queue with non-preemptive priorities.
%
% [W, RHO] = QSYS_MMC_PRIO(LAMBDA, MU, C) returns the per-class mean response
% times of an M/M/C queue with head-of-line (non-preemptive) priorities,
% class 1 highest, and a common exponential service rate MU for all classes.
% With A = sum(LAMBDA)/MU < C and Erlang C probability C(C,A),
%
%   E[W_i] = (C(C,A)/(C MU)) / ((1 - sum_{j<i} LAMBDA_j/(C MU)) (1 - sum_{j<=i} LAMBDA_j/(C MU))),
%   E[T_i] = E[W_i] + 1/MU.
%
% Outputs:
%   W   - per-class mean response times (column)
%   RHO - Q/(1+Q) with Q = sum(LAMBDA.*W), as in QSYS_MG1_PRIO
%   RES - struct with meanSojournTime, meanWaitingTime, meanQueueLength
%         (per class), probWait (C(C,A)), utilization (A/C), analyzer
%
% Reference: J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Table 27.
%
% See also QSYS_MG1_PRIO, QSYS_MMK
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = reshape(lambda, [], 1);
if any(lambda <= 0) || ~isscalar(mu) || mu <= 0
    line_error('LINE:input:Argument', mfilename, 'lambda must be positive and mu a positive scalar');
end
if ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error('LINE:input:Argument', mfilename, 'c must be a positive integer');
end
A = sum(lambda) / mu;
if A >= c
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: lambda/(c mu) = %g >= 1', A/c));
end
B = 1;
for k = 1:c
    B = A * B / (k + A * B);
end
C = c * B / (c - A * (1 - B));
sig = [0; cumsum(lambda)] / (c * mu);
R = length(lambda);
Wq = zeros(R, 1);
for i = 1:R
    Wq(i) = (C / (c*mu)) / ((1 - sig(i)) * (1 - sig(i+1)));
end
W = Wq + 1/mu;
Q = sum(lambda .* W);
rho = Q / (1 + Q);
if nargout > 2
    res = struct('meanSojournTime', W, 'meanWaitingTime', Wq, 'meanQueueLength', lambda .* W, ...
        'probWait', C, 'utilization', A/c, 'analyzer', sprintf('exact:M/M/%d-prio', c));
end
end
