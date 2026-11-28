function [W,rho,res]=qsys_mmk(lambda,mu,k,varargin)
% W=QSYS_MMK(LAMBDA,MU,K)
%
% [W, RHO] = QSYS_MMK(LAMBDA, MU, K) returns the mean response time W and
% the per-server utilization RHO = LAMBDA/(K MU) of the M/M/K queue.
%
% [W, RHO, RES] = QSYS_MMK(..., 'tPoints', T, 'percentiles', P, 'nmax', N)
% also returns a struct with
%   meanQueueLength, varQueueLength, meanQueueLengthQ, varQueueLengthQ,
%   meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
%   probWait (Erlang C), condMeanWaitingTime, throughput, utilization,
%   queueLengthDist ([P_0..P_N], default N until the tail is below 1e-14),
%   tPoints, waitingTimeCdf, sojournTimeCdf, percentiles,
%   waitingTimePercentile, sojournTimePercentile, analyzer
%
% References: J. Sztrik, Basic Queueing Theory, 2021, Table 5; I. Adan and
% J. Resing, Queueing Systems, 2015, Secs. 5.2-5.3 and Remark 11.3.2.
rho = lambda/mu/k;
Q = rho/(1-rho)*ErlangC(k, rho) + k * rho;
W = Q / lambda;
if rho >= 1 % saturated: no steady state, the mean response time is unbounded
    W = Inf;
end
if nargout > 2
    tPoints = []; pct = []; nmax = [];
    for i = 1:2:numel(varargin)
        switch lower(varargin{i})
            case 'tpoints', tPoints = varargin{i+1}(:)';
            case 'percentiles', pct = varargin{i+1}(:)';
            case 'nmax', nmax = varargin{i+1};
            otherwise
                line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
        end
    end
    if rho >= 1
        line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
    end
    A = lambda/mu; a = rho;
    B = 1;
    for j = 1:k
        B = A*B/(j + A*B);
    end
    C = k*B/(k - A*(1 - B));
    theta = k*mu*(1 - a);
    EQ = C*a/(1 - a);
    VQ = a*C*(1 + a - a*C)/(1 - a)^2;
    EW = C/theta;
    VW = C*(2 - C)/theta^2;
    res = struct();
    res.meanQueueLength = EQ + A;
    res.varQueueLength = VQ + A*(1 + C);
    res.meanQueueLengthQ = EQ;
    res.varQueueLengthQ = VQ;
    res.meanWaitingTime = EW;
    res.varWaitingTime = VW;
    res.meanSojournTime = EW + 1/mu;
    res.varSojournTime = VW + 1/mu^2;
    res.probWait = C;
    res.condMeanWaitingTime = 1/theta;
    res.throughput = lambda;
    res.utilization = a;
    if isempty(nmax)
        nmax = k + max(1, ceil(log(1e-14*(1 - a))/log(a)));
    end
    n = 0:nmax;
    logp = n*log(A) - gammaln(min(n, k) + 1) - max(n - k, 0)*log(k);
    lognorm = [logp(1:k), n(k+1)*log(A) - gammaln(k+1) - log(1 - a)];
    mx = max(lognorm);
    res.queueLengthDist = exp(logp - (mx + log(sum(exp(lognorm - mx)))));
    Tccdf = @(t) sojourn_ccdf(t, C, theta, mu);
    if ~isempty(tPoints)
        t = max(tPoints, 0);
        res.tPoints = tPoints;
        res.waitingTimeCdf = (tPoints >= 0) .* (1 - C*exp(-theta*t));
        res.sojournTimeCdf = 1 - arrayfun(Tccdf, tPoints);
    end
    if ~isempty(pct)
        res.percentiles = pct;
        res.waitingTimePercentile = max(0, log(100*C./(100 - pct))/theta);
        res.sojournTimePercentile = arrayfun(@(r) ccdf_inverse(Tccdf, 1 - r/100, 50/min(mu, theta)), pct);
    end
    res.analyzer = sprintf('exact:M/M/%d', k);
end
end

function C = ErlangC(k, rho)
% Erlang-C formula
% The probability that an arriving customer is forced to join the queue
% (all servers are occupied). Computed from the Erlang B recursion
% B_j = A B_{j-1}/(j + A B_{j-1}), A = k*rho, and C = B/(1 - rho(1-B)): the
% textbook sum of (k rho)^j/j! overflows to Inf/Inf = NaN from about k = 150.
A = k*rho;
B = 1;
for j=1:k
    B = A*B/(j + A*B);
end
C = B / (1 - rho*(1 - B));
end

function v = sojourn_ccdf(t, C, theta, mu)
% P(W + S > t), W = 0 w.p. 1-C, else Exp(theta); S ~ Exp(mu)
if t < 0
    v = 1;
elseif abs(theta - mu) > 1e-12*mu
    G = C*mu/(mu - theta);
    v = (1 - G)*exp(-mu*t) + G*exp(-theta*t);
else
    v = (1 + C*mu*t)*exp(-mu*t);
end
end

function x = ccdf_inverse(ccdf, target, hi)
if ccdf(0) <= target
    x = 0;
    return
end
lo = 0;
while ccdf(hi) > target
    hi = 2*hi;
end
for it = 1:200
    mid = (lo + hi)/2;
    if ccdf(mid) > target
        lo = mid;
    else
        hi = mid;
    end
    if hi - lo <= 1e-12*max(1, hi)
        break
    end
end
x = (lo + hi)/2;
end
