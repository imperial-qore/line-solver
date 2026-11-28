function result = qsys_engset(alpha, mu, c, K)
% QSYS_ENGSET Exact analysis of the Engset loss system M/G/c/c/K.
%
% RESULT = QSYS_ENGSET(ALPHA, MU, C, K) analyzes K sources, each idle for an
% exponential time of rate ALPHA before offering a request, and C servers
% with no waiting room, mean service time 1/MU, C <= K. A request finding all
% C servers busy is lost and its source starts a new idle period. With
% BETA = ALPHA/MU the offered load per idle source,
%
%   P_n[K] = binom(K,n) BETA^n / sum_{k=0}^{C} binom(K,k) BETA^k,  n = 0..C.
%
% The time congestion is P_C[K]; by the arrival theorem a request sees the
% system with K-1 sources, so the call (Engset) congestion is P_C[K-1]. The
% result is insensitive to the service-time distribution beyond its mean.
%
% Returns a struct with fields:
%   timeCongestion    - P_C[K], fraction of time all servers are busy
%   callCongestion    - P_C[K-1], probability a request is lost
%   offeredRate       - ALPHA*(K - E[N]), request rate
%   throughput        - carried rate, MU*E[N] = offeredRate*(1 - callCongestion)
%   meanBusyServers   - E[N]
%   varBusyServers    - Var(N)
%   utilization       - E[N]/C
%   meanSojournTime   - 1/MU (carried requests are served at once)
%   queueLengthDist   - [P_0 ... P_C]
%   analyzer          - identifier string
%
% Example:
%   r = qsys_engset(0.2, 1, 3, 10);
%
% References:
%   T. O. Engset, Die Wahrscheinlichkeitsrechnung zur Bestimmung der
%   Waehlerzahl in automatischen Fernsprechaemtern, Elektrotechnische
%   Zeitschrift 39(31), 1918.
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Sec. 3.1.
%
% See also QSYS_MMCC, QSYS_MMCKK, LOSSN_ERLANGFP
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isnumeric(alpha) || ~isscalar(alpha) || ~isreal(alpha) || alpha <= 0
    line_error(mfilename, 'alpha must be a positive real scalar');
end
if ~isnumeric(mu) || ~isscalar(mu) || ~isreal(mu) || mu <= 0
    line_error(mfilename, 'mu must be a positive real scalar');
end
if ~isnumeric(c) || ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error(mfilename, 'c must be a positive integer');
end
if ~isnumeric(K) || ~isscalar(K) || K < c || floor(K) ~= K
    line_error(mfilename, 'K must be an integer >= c');
end

beta = alpha / mu;
p = engset_dist(beta, c, K);
if K > 1
    pK1 = engset_dist(beta, min(c, K-1), K-1);
    if c <= K-1
        callCong = pK1(end);
    else
        callCong = 0;   % with K-1 others and c = K servers a request is never lost
    end
else
    callCong = 0;
end
n = 0:c;
EN = n * p(:);

result = struct();
result.timeCongestion = p(end);
result.callCongestion = callCong;
result.offeredRate = alpha * (K - EN);
result.throughput = mu * EN;
result.meanBusyServers = EN;
result.varBusyServers = (n.^2) * p(:) - EN^2;
result.utilization = EN / c;
result.meanSojournTime = 1 / mu;
result.queueLengthDist = p;
result.analyzer = sprintf('exact:Engset M/G/%d/%d/%d', c, c, K);
end

function p = engset_dist(beta, c, K)
n = 0:c;
logp = gammaln(K+1) - gammaln(n+1) - gammaln(K-n+1) + n*log(beta);
p = exp(logp - max(logp));
p = p / sum(p);
end
