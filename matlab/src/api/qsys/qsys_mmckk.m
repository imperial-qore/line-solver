function result = qsys_mmckk(alpha, mu, c, K, varargin)
% QSYS_MMCKK Exact analysis of the finite-source M/M/c/K/K (machine repair) queue.
%
% RESULT = QSYS_MMCKK(ALPHA, MU, C, K) analyzes K sources (machines), each
% operating for an exponential time of rate ALPHA before requesting service,
% served FCFS by C exponential servers of rate MU each, 1 <= C <= K. C = 1 is
% the M/M/1/K/K queue. The number of requests at the service facility is the
% birth-death process with birth rate (K-n)*ALPHA and death rate min(n,C)*MU:
%
%   P_n = binom(K,n) z^-n P_0                       0 <= n <= C
%   P_n = n!/(C! C^(n-C)) binom(K,n) z^-n P_0       C <  n <= K,   z = MU/ALPHA
%
% A request finds n others at the facility with the arrival-epoch probability
% Pi_n = (K-n) P_n / (K - E[N]), n = 0..K-1 (the time-stationary law of the
% system with K-1 sources). Under FCFS a request that finds n >= C waits for
% n-C+1 completions at rate C*MU, so W is a mixture of Erlang laws and
%
%   P(W > t) = sum_{n>=C} Pi_n Q(n-C; C MU t),  Q(k;x) = sum_{i<=k} x^i e^-x / i!
%
% and T = W + S with S ~ Exp(MU) independent of W.
%
% RESULT = QSYS_MMCKK(..., 'tPoints', T) also returns the waiting and
% sojourn time CDFs at the points T; 'percentiles', R (in percent, 0 < R < 100)
% returns the matching percentiles of W and T.
%
% Returns a struct with fields:
%   meanQueueLength      - E[N], mean number at the facility (waiting + in service)
%   varQueueLength       - Var(N)
%   meanQueueLengthQ     - E[Q], mean number waiting
%   meanWaitingTime      - E[W]
%   varWaitingTime       - Var(W)
%   meanSojournTime      - E[T] = E[W] + 1/MU
%   varSojournTime       - Var(T) = Var(W) + 1/MU^2
%   probWait             - P(W > 0) = sum_{n>=C} Pi_n
%   condMeanWaitingTime  - E[W | W > 0]
%   throughput           - ALPHA*(K - E[N]), request rate = completion rate
%   utilization          - per-server utilization, throughput/(C*MU)
%   meanOperating        - mean number of sources in operation, K - E[N]
%   queueLengthDist      - [P_0 ... P_K]
%   arrivalDist          - [Pi_0 ... Pi_{K-1}]
%   tPoints, waitingTimeCdf, sojournTimeCdf          (with 'tPoints')
%   percentiles, waitingTimePercentile, sojournTimePercentile (with 'percentiles')
%   analyzer             - identifier string
%
% Example:
%   r = qsys_mmckk(0.1, 1, 2, 10);   % 10 machines, 2 repairmen
%
% Reference:
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Secs. 3.2 and
%   3.4 (Tables 10 and 12).
%
% See also QSYS_MG1KK, QSYS_ENGSET, QSYS_DDCKK, QSYS_MMCK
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
opts = parse_opts(varargin{:});

% Stationary distribution in log space (binomials and factorials overflow)
n = 0:K;
logp = gammaln(K+1) - gammaln(n+1) - gammaln(K-n+1) + n*log(alpha/mu);
hi = n > c;
logp(hi) = logp(hi) + gammaln(n(hi)+1) - gammaln(c+1) - (n(hi)-c)*log(c);
p = exp(logp - max(logp));
p = p / sum(p);

L = n * p(:);
L2 = (n.^2) * p(:);
Lq = max(n - c, 0) * p(:);
X = alpha * (K - L);
Pi = (K - n(1:K)) .* p(1:K) / (K - L);

% Waiting time: Erlang(m, theta) with m = n-c+1 phases after an arrival seeing n >= c
theta = c * mu;
nw = c:(K-1);
m = nw - c + 1;
Piw = Pi(nw+1);
probWait = sum(Piw);
EW = sum(Piw .* m) / theta;
EW2 = sum(Piw .* m .* (m+1)) / theta^2;

result = struct();
result.meanQueueLength = L;
result.varQueueLength = L2 - L^2;
result.meanQueueLengthQ = Lq;
result.meanWaitingTime = EW;
result.varWaitingTime = EW2 - EW^2;
result.meanSojournTime = EW + 1/mu;
result.varSojournTime = EW2 - EW^2 + 1/mu^2;
result.probWait = probWait;
if probWait > 0
    result.condMeanWaitingTime = EW / probWait;
else
    result.condMeanWaitingTime = 0;
end
result.throughput = X;
result.utilization = X / (c*mu);
result.meanOperating = K - L;
result.queueLengthDist = p;
result.arrivalDist = Pi;

Wccdf = @(t) wait_ccdf(t, Piw, m, theta);
Tccdf = @(t) sojourn_ccdf(t, Pi, Piw, m, theta, mu, c);
if ~isempty(opts.tPoints)
    result.tPoints = opts.tPoints;
    result.waitingTimeCdf = arrayfun(@(t) 1 - Wccdf(t), opts.tPoints);
    result.sojournTimeCdf = arrayfun(@(t) 1 - Tccdf(t), opts.tPoints);
end
if ~isempty(opts.percentiles)
    result.percentiles = opts.percentiles;
    hiT = (K + 50) / min(mu, theta);   % ccdf at hiT is below 1e-12 for any r < 100
    result.waitingTimePercentile = arrayfun(@(r) ccdf_inverse(Wccdf, 1 - r/100, hiT), opts.percentiles);
    result.sojournTimePercentile = arrayfun(@(r) ccdf_inverse(Tccdf, 1 - r/100, hiT), opts.percentiles);
end
result.analyzer = sprintf('exact:M/M/%d/%d/%d', c, K, K);
end

function v = wait_ccdf(t, Piw, m, theta)
if t < 0
    v = 1;
    return
end
v = sum(Piw .* gammainc(theta*t, m, 'upper'));
end

function v = sojourn_ccdf(t, Pi, Piw, m, theta, mu, c)
% P(T > t), T = W + S, S ~ Exp(mu). For c = 1 the waiting phases share the
% service rate, so T is Erlang(m+1, mu); otherwise
% P(Erl(m,theta) + Exp(mu) > t) = Q(m-1; theta t)
%   + e^{-mu t} (theta/(theta-mu))^m P(Erl(m, theta-mu) <= t).
if t < 0
    v = 1;
    return
end
c0 = sum(Pi(1:c));                    % arrivals that start service at once
v = c0 * exp(-mu*t);
if c == 1
    v = v + sum(Piw .* gammainc(mu*t, m+1, 'upper'));
else
    d = theta - mu;
    lower = gammainc(d*t, m, 'lower');
    cross = zeros(size(m));
    pos = lower > 0;
    cross(pos) = exp(m(pos)*log(theta/d) - mu*t + log(lower(pos)));
    v = v + sum(Piw .* (gammainc(theta*t, m, 'upper') + cross));
end
end

function x = ccdf_inverse(ccdf, target, hi)
% Smallest x >= 0 with ccdf(x) <= target, by bisection on a monotone ccdf.
if ccdf(0) <= target
    x = 0;
    return
end
lo = 0;
while ccdf(hi) > target
    hi = 2*hi;
end
for it = 1:200
    mid = (lo + hi) / 2;
    if ccdf(mid) > target
        lo = mid;
    else
        hi = mid;
    end
    if hi - lo <= 1e-12 * max(1, hi)
        break
    end
end
x = (lo + hi) / 2;
end

function opts = parse_opts(varargin)
opts = struct('tPoints', [], 'percentiles', []);
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'tpoints'
            opts.tPoints = varargin{i+1}(:)';
        case 'percentiles'
            r = varargin{i+1}(:)';
            if any(r <= 0 | r >= 100)
                line_error(mfilename, 'percentiles must lie in (0, 100)');
            end
            opts.percentiles = r;
        otherwise
            line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
end
