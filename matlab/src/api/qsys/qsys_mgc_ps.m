function result = qsys_mgc_ps(lambda, mu, c)
% QSYS_MGC_PS Exact analysis of the M/G/c processor-sharing queue.
%
% RESULT = QSYS_MGC_PS(LAMBDA, MU, C) analyzes Poisson arrivals of rate
% LAMBDA, mean service requirement 1/MU and C servers shared by the N jobs
% present: each job is served at rate MU when N <= C and at rate C*MU/N
% otherwise. The number of jobs is insensitive to the service distribution
% beyond its mean and has the M/M/C law
%
%   P_n = P_0 A^n/n!  (n <= C),   P_n = P_0 A^n/(C! C^(n-C))  (n > C),
%
% with A = LAMBDA/MU and stability A < C. The mean response time follows by
% Little's law, E[T] = E[N]/LAMBDA.
%
% Returns a struct with fields:
%   meanQueueLength, varQueueLength, meanSojournTime, throughput,
%   utilization (A/C), queueLengthDist (P_0..P_nmax with tail mass below
%   1e-14), tailRatio (P_{n+1}/P_n = A/C for n >= C), analyzer
%
% Reference: J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021,
% Table 26.
%
% See also QSYS_MMK, QSYS_MG1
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
a = A / c;
if a >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: lambda/(c mu) = %g >= 1', a));
end
% Erlang C via the stable Erlang B recursion
B = 1;
for k = 1:c
    B = A * B / (k + A * B);
end
C = c * B / (c - A * (1 - B));
EQ = C * a / (1 - a);
VQ = a * C * (1 + a - a*C) / (1 - a)^2;
EN = EQ + A;
VN = VQ + A * (1 + C);

% distribution truncated where the geometric tail falls below 1e-14
n = 0:c;
logp = n * log(A) - gammaln(n + 1);
logpc = logp(end);
ntail = max(0, ceil(log(1e-14 * (1 - a)) / log(a)));
logp = [logp, logpc + (1:ntail) * log(a)];
% P_0 = [sum_{n<c} A^n/n! + A^c/(c!(1-a))]^-1, in log space
lognorm = [logp(1:c), logpc - log(1 - a)];
mx = max(lognorm);
logP0 = -(mx + log(sum(exp(lognorm - mx))));
pn = exp(logp + logP0);

result = struct();
result.meanQueueLength = EN;
result.varQueueLength = VN;
result.meanSojournTime = EN / lambda;
result.throughput = lambda;
result.utilization = a;
result.queueLengthDist = pn;
result.tailRatio = a;
result.analyzer = sprintf('exact:M/G/%d-PS', c);
end
