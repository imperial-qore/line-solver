function result = qsys_mmck(lambda, mu, c, K, varargin)
% QSYS_MMCK Exact closed-form analysis of an M/M/c/K queue.
%
% RESULT = QSYS_MMCK(LAMBDA, MU, C, K) analyzes an M/M/c/K queue with:
%   LAMBDA - Poisson arrival rate (positive scalar)
%   MU     - Exponential service rate per server (positive scalar)
%   C      - Number of servers (positive integer)
%   K      - System capacity, total jobs allowed (integer, K >= C)
%
% Stationary distribution (Erlang-B/C truncated form):
%   a = lambda/mu, rho = a/c
%   p_n = (a^n / n!) * p_0                    for 0 <= n <= c
%   p_n = (a^c / c!) * rho^(n-c) * p_0        for c <= n <= K
%   p_0 = 1 / [ sum_{n=0}^{c-1} a^n/n! + (a^c/c!) * sum_{n=0}^{K-c} rho^n ]
%
% Returns a struct with fields:
%   meanQueueLength    - Mean number of jobs in system, L
%   meanQueueLengthQ   - Mean number waiting in queue, Lq
%   meanWaitingTime    - Mean waiting time in queue, Wq (Little)
%   meanSojournTime    - Mean sojourn time, W = Wq + 1/mu
%   utilization        - Per-server utilization, lambda_eff/(c*mu)
%   throughput         - Effective throughput, lambda*(1 - p_K)
%   lossProbability    - Blocking probability, p_K
%   queueLengthDist    - Distribution as 1x(K+1) row: [p_0, p_1, ..., p_K]
%   varQueueLength     - Var(N)
%   arrivalDist        - law seen by accepted arrivals, Pi_n = p_n/(1-p_K), n < K
%   probWait           - P(W > 0) = sum_{n>=c} Pi_n
%   condMeanWaitingTime- E[W | W > 0]
%   varWaitingTime, varSojournTime
%   tPoints, waitingTimeCdf, sojournTimeCdf          (option 'tPoints', T)
%   percentiles, waitingTimePercentile, sojournTimePercentile (option
%                        'percentiles', R with R in percent)
%   analyzer           - Identifier string
%
% Examples:
%   r = qsys_mmck(1, 1, 2, 4);   % M/M/2/4 with rho = 0.5
%   r.meanQueueLength            % 1.1304
%   r.lossProbability            % 0.0435
%
% An accepted arrival that finds n >= c waits for n-c+1 completions at rate
% c*mu, so W is a mixture of Erlang laws and T = W + S with S ~ Exp(mu)
% (Sztrik 2021, Table 8; Zukerman 2025, Sec. 12.4).
%
% See also QSYS_MMCKK, QSYS_MM1K_LOSS, QSYS_MMK, QSYS_MAPDC
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% Input validation
if ~isnumeric(lambda) || ~isscalar(lambda) || ~isreal(lambda) || lambda <= 0
    line_error(mfilename, 'lambda must be a positive real scalar');
end
if ~isnumeric(mu) || ~isscalar(mu) || ~isreal(mu) || mu <= 0
    line_error(mfilename, 'mu must be a positive real scalar');
end
if ~isnumeric(c) || ~isscalar(c) || ~isreal(c) || c < 1 || floor(c) ~= c
    line_error(mfilename, 'c must be a positive integer');
end
if ~isnumeric(K) || ~isscalar(K) || ~isreal(K) || K < c || floor(K) ~= K
    line_error(mfilename, 'K must be an integer >= c');
end

a = lambda / mu;
rho = a / c;

% Build unnormalized stationary distribution
p = zeros(1, K+1);
% Levels 0..c-1: Erlang-B partial sum terms
for n = 0:(c-1)
    p(n+1) = a^n / factorial(n);
end
% Levels c..K: geometric tail in rho beyond level c
ac_over_cfact = a^c / factorial(c);
for n = c:K
    p(n+1) = ac_over_cfact * rho^(n-c);
end
% Normalize
S = sum(p);
if ~isfinite(S) || S <= 0
    line_error('LINE:numerical:Overflow', mfilename, 'Stationary distribution failed to normalize (numerical overflow?)');
end
p = p / S;

% Performance metrics
levels = 0:K;
L = levels * p(:);                    % Mean # in system
p_K = p(K+1);                         % Blocking probability
lambdaEff = lambda * (1 - p_K);       % Effective throughput
n_waiting = max(0, levels - c);       % Jobs waiting at each level
Lq = n_waiting * p(:);                % Mean # in queue
util = lambdaEff / (c * mu);          % Per-server utilization
if lambdaEff > 0
    Wq = Lq / lambdaEff;
    W = L / lambdaEff;
else
    Wq = 0;
    W = 0;
end

result = struct();
result.meanQueueLength  = L;
result.meanQueueLengthQ = Lq;
result.meanWaitingTime  = Wq;
result.meanSojournTime  = W;
result.utilization      = util;
result.throughput       = lambdaEff;
result.lossProbability  = p_K;
result.queueLengthDist  = p;
result.varQueueLength   = (levels.^2) * p(:) - L^2;
Pi = p(1:K) / (1 - p_K);
result.arrivalDist      = Pi;
nw = c:(K-1);
m = nw - c + 1;
Piw = Pi(nw+1);
theta = c * mu;
probWait = sum(Piw);
EW2 = sum(Piw .* m .* (m+1)) / theta^2;
result.probWait         = probWait;
if probWait > 0
    result.condMeanWaitingTime = Wq / probWait;
else
    result.condMeanWaitingTime = 0;
end
result.varWaitingTime   = EW2 - Wq^2;
result.varSojournTime   = EW2 - Wq^2 + 1/mu^2;
tPoints = []; pct = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'tpoints', tPoints = varargin{i+1}(:)';
        case 'percentiles', pct = varargin{i+1}(:)';
        otherwise
            line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
Wccdf = @(t) mmck_wait_ccdf(t, Piw, m, theta);
Tccdf = @(t) mmck_sojourn_ccdf(t, Pi, Piw, m, theta, mu, c);
if ~isempty(tPoints)
    result.tPoints = tPoints;
    result.waitingTimeCdf = arrayfun(@(t) 1 - Wccdf(t), tPoints);
    result.sojournTimeCdf = arrayfun(@(t) 1 - Tccdf(t), tPoints);
end
if ~isempty(pct)
    if any(pct <= 0 | pct >= 100)
        line_error(mfilename, 'percentiles must lie in (0, 100)');
    end
    result.percentiles = pct;
    hiT = (K + 50) / min(mu, theta);
    result.waitingTimePercentile = arrayfun(@(r) mmck_ccdf_inverse(Wccdf, 1 - r/100, hiT), pct);
    result.sojournTimePercentile = arrayfun(@(r) mmck_ccdf_inverse(Tccdf, 1 - r/100, hiT), pct);
end
result.analyzer         = sprintf('exact:M/M/%d/%d', c, K);
end

function v = mmck_wait_ccdf(t, Piw, m, theta)
if t < 0
    v = 1;
    return
end
v = sum(Piw .* gammainc(theta*t, m, 'upper'));
end

function v = mmck_sojourn_ccdf(t, Pi, Piw, m, theta, mu, c)
% P(Erl(m,theta) + Exp(mu) > t) = Q(m-1; theta t)
%   + e^{-mu t} (theta/(theta-mu))^m P(Erl(m, theta-mu) <= t), and T is
% Erlang(m+1, mu) when c = 1.
if t < 0
    v = 1;
    return
end
v = sum(Pi(1:min(c, numel(Pi)))) * exp(-mu*t);
if isempty(m)
    return
end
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

function x = mmck_ccdf_inverse(ccdf, target, hi)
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
