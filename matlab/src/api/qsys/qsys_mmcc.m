function result = qsys_mmcc(lambda, mu, c)
% QSYS_MMCC Exact analysis of the Erlang loss system M/M/c/c (and M/G/c/c).
%
% RESULT = QSYS_MMCC(LAMBDA, MU, C) analyzes C servers with no waiting room,
% Poisson arrivals of rate LAMBDA and mean service time 1/MU. With offered
% traffic A = LAMBDA/MU,
%
%   P_n = (A^n/n!) / sum_{k=0}^{C} A^k/k!,   n = 0..C,
%
% and the blocking probability is the Erlang B formula B(C,A) = P_C, computed
% with the stable recursion B(0,A) = 1, B(c,A) = A B(c-1,A)/(c + A B(c-1,A)).
% All results are insensitive to the service-time distribution beyond its
% mean, except that the sojourn time equals the service time.
%
% Returns a struct with fields:
%   blockingProb     - Erlang B, B(C,A)
%   throughput       - carried rate LAMBDA (1 - B)
%   lostRate         - LAMBDA B
%   offeredTraffic   - A
%   carriedTraffic   - A (1 - B) = mean number of busy servers
%   overflowTraffic  - A B
%   meanQueueLength  - mean number in system, A (1 - B)
%   varQueueLength   - Var(N)
%   utilization      - per-server utilization, A (1 - B)/C
%   meanSojournTime  - 1/MU
%   queueLengthDist  - [P_0 ... P_C]
%   analyzer         - identifier string
%
% Example:
%   r = qsys_mmcc(8, 1, 10);
%
% References:
%   A. K. Erlang, Solution of some problems in the theory of probabilities of
%   significance in automatic telephone exchanges, 1917.
%   I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015, Secs. 11.2-11.3.
%
% See also QSYS_ENGSET, QSYS_MMCK, LOSSN_ERLANGFP
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isnumeric(lambda) || ~isscalar(lambda) || lambda <= 0
    line_error(mfilename, 'lambda must be a positive scalar');
end
if ~isnumeric(mu) || ~isscalar(mu) || mu <= 0
    line_error(mfilename, 'mu must be a positive scalar');
end
if ~isnumeric(c) || ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error(mfilename, 'c must be a positive integer');
end
A = lambda / mu;
B = 1;
for k = 1:c
    B = A * B / (k + A * B);
end
n = 0:c;
logp = n * log(A) - gammaln(n + 1);
p = exp(logp - max(logp));
p = p / sum(p);
EN = A * (1 - B);

result = struct();
result.blockingProb = B;
result.throughput = lambda * (1 - B);
result.lostRate = lambda * B;
result.offeredTraffic = A;
result.carriedTraffic = EN;
result.overflowTraffic = A * B;
result.meanQueueLength = EN;
result.varQueueLength = (n.^2) * p(:) - EN^2;
result.utilization = EN / c;
result.meanSojournTime = 1 / mu;
result.queueLengthDist = p;
result.analyzer = sprintf('exact:M/M/%d/%d', c, c);
end
