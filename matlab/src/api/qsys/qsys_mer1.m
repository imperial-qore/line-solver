function result = qsys_mer1(lambda, mu, r, varargin)
% QSYS_MER1 Exact analysis of the M/E_r/1 queue by the method of phases.
%
% RESULT = QSYS_MER1(LAMBDA, MU, R) analyzes Poisson arrivals of rate LAMBDA
% and Erlang-R service with phase rate MU (E[S] = R/MU, rho = LAMBDA R/MU < 1).
% The number of phases of work in the system has
%
%   p_n = sum_{k=1}^{R} c_k x_k^n,   c_k = (1-rho)/prod_{j~=k} (1 - x_j/x_k),
%
% where x_1..x_R are the R roots with |x| < 1 of MU x^(R+1) - (LAMBDA+MU) x^R + LAMBDA = 0.
% The number of customers is q_0 = p_0, q_i = sum_{n=(i-1)R+1}^{iR} p_n. Under
% FCFS the waiting time is the work found, so
%
%   P(W > t) = sum_k c_k x_k/(1-x_k) exp(-MU (1-x_k) t),
%
% and T = W + S has P(T > t) = sum_n p_n Q(n+R-1; MU t). Moments follow from
% the Pollaczek-Khinchine formulas with E[S^k] = R(R+1)...(R+k-1)/MU^k.
%
% Options:
%   'tPoints', T     - waiting and sojourn time CDFs at T
%   'percentiles', P - percentiles of W and T (P in percent)
%   'nmax', NMAX     - number of customer levels in queueLengthDist
%                      (default: until the remaining mass is below 1e-14)
%
% Returns a struct with fields:
%   meanQueueLength, varQueueLength, meanQueueLengthQ, varQueueLengthQ,
%   meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
%   probWait, condMeanWaitingTime, throughput, utilization,
%   queueLengthDist ([q_0 ...]), phaseDist ([p_0 ...]), roots, coeffs,
%   tPoints/waitingTimeCdf/sojournTimeCdf, percentiles/
%   waitingTimePercentile/sojournTimePercentile, analyzer
%
% Reference: I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015, Ch. 6.
%
% See also QSYS_MG1, QSYS_MD1, QSYS_MH21
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tPoints = []; pct = []; nmax = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'tpoints', tPoints = varargin{i+1}(:)';
        case 'percentiles'
            pct = varargin{i+1}(:)';
            if any(pct <= 0 | pct >= 100)
                line_error(mfilename, 'percentiles must lie in (0, 100)');
            end
        case 'nmax', nmax = varargin{i+1};
        otherwise
            line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
if ~isscalar(lambda) || lambda <= 0 || ~isscalar(mu) || mu <= 0
    line_error(mfilename, 'lambda and mu must be positive scalars');
end
if ~isscalar(r) || r < 1 || floor(r) ~= r
    line_error(mfilename, 'r must be a positive integer');
end
rho = lambda * r / mu;
if rho >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
end
x = roots([mu, -(lambda + mu), zeros(1, r-1), lambda]);
x = x(abs(x) < 1 - 1e-10);
if numel(x) ~= r
    line_error('LINE:numerical:Root', mfilename, sprintf('found %d roots inside the unit disk, expected %d', numel(x), r));
end
x = x(:).';
ck = zeros(1, r);
for k = 1:r
    others = x([1:k-1, k+1:r]);
    ck(k) = (1 - rho) / prod(1 - others / x(k));
end
ES = r/mu; ES2 = r*(r+1)/mu^2; ES3 = r*(r+1)*(r+2)/mu^3;
[~, ~, m] = qsys_mg1(lambda, 1/ES, sqrt(ES2/ES^2 - 1), 'ES3', ES3);

% phase and customer distributions
xmax = max(abs(x));
if isempty(nmax)
    nph = ceil(log(1e-14 * (1 - xmax) / max(abs(ck))) / log(xmax)) + r;
    nph = max(nph, r);
    nlev = ceil(nph / r);
else
    nlev = nmax;
end
nph = nlev * r;
nn = (0:nph)';
p = real(sum(ck .* x.^nn, 2)).';
p = max(p, 0);
q = zeros(1, nlev + 1);
q(1) = p(1);
for i = 1:nlev
    q(i+1) = sum(p((i-1)*r + 2 : i*r + 1));
end

result = m;
result.queueLengthDist = q;
result.phaseDist = p;
result.roots = x;
result.coeffs = ck;
Wccdf = @(t) (t < 0) + (t >= 0) .* real(sum(ck .* x ./ (1 - x) .* exp(-mu * (1 - x) * t)));
Tccdf = @(t) (t < 0) + (t >= 0) .* sum(p .* gammainc(mu*max(t,0), (0:nph) + r, 'upper'));
if ~isempty(tPoints)
    result.tPoints = tPoints;
    result.waitingTimeCdf = 1 - arrayfun(Wccdf, tPoints);
    result.sojournTimeCdf = 1 - arrayfun(Tccdf, tPoints);
end
if ~isempty(pct)
    result.percentiles = pct;
    hi = 50 / (mu * (1 - xmax));
    result.waitingTimePercentile = arrayfun(@(rr) ccdf_inverse(Wccdf, 1 - rr/100, hi), pct);
    result.sojournTimePercentile = arrayfun(@(rr) ccdf_inverse(Tccdf, 1 - rr/100, hi), pct);
end
result.analyzer = sprintf('exact:M/E%d/1', r);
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
