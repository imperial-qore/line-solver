function result = qsys_gimc(LA, mu, c, varargin)
% QSYS_GIMC Exact analysis of the GI/M/c queue.
%
% RESULT = QSYS_GIMC(ADIST, MU, C) analyzes renewal arrivals with
% interarrival Distribution ADIST (its evalLST and getMean are used), C
% exponential servers of rate MU each and FCFS order.
%
% RESULT = QSYS_GIMC(LST, MU, C, 'lambda', LAMBDA) gives the interarrival
% law as a function handle LST(s) = E[exp(-s A)] and the arrival rate
% LAMBDA = 1/E[A].
%
% Let A = LAMBDA/MU < C, omega in (0,1) the root of omega = LST(C MU (1-omega)),
% g_j = LST(j MU), C_0 = 1, C_j = prod_{i<=j} g_i/(1-g_i), and
%   D   = [1/(1-omega) + sum_{j=1}^{C} binom(C,j) (C(1-g_j)-j)/(C_j (1-g_j)(C(1-omega)-j))]^-1,
%   U_n = D C_n sum_{j=n+1}^{C} binom(C,j) (C(1-g_j)-j)/(C_j (1-g_j)(C(1-omega)-j)).
% The number found by an arrival has Pi_n = D omega^(n-C), n >= C-1, and
% Pi_n = sum_{i=n}^{C-1} (-1)^(i-n) binom(i,n) U_i, n <= C-2. Then
%   P(W > t) = D/(1-omega) exp(-C MU (1-omega) t),   E[W] = D/(C MU (1-omega)^2),
% T = W + S with S ~ Exp(MU), and the time-stationary law is
%   P_n = A Pi_{n-1}/min(n,C) (n >= 1),  P_0 = 1 - sum_{n>=1} P_n.
% For C = 1 this is the GI/M/1 queue (D = 1 - omega).
%
% Options:
%   'lambda', LAMBDA     - arrival rate (required with an LST handle)
%   'tPoints', T         - return waiting and sojourn time CDFs at T
%   'percentiles', R     - return percentiles of W and T (R in percent)
%   'nmax', NMAX         - length of queueLengthDist and arrivalDist
%                          (default: until the geometric tail is below 1e-14)
%
% Returns a struct with fields:
%   meanQueueLength, varQueueLength, meanQueueLengthQ, varQueueLengthQ,
%   meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
%   probWait, condMeanWaitingTime, throughput, utilization (A/C), omega,
%   queueLengthDist ([P_0..]), arrivalDist ([Pi_0..]),
%   tPoints/waitingTimeCdf/sojournTimeCdf, percentiles/waitingTimePercentile/
%   sojournTimePercentile, analyzer
%
% The alternating sums for Pi_n, n <= C-2, lose accuracy for large C; the
% result is checked against sum Pi_n = 1 and a numerical error is raised
% when the check fails.
%
% References:
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Table 21.
%   L. Takacs, Introduction to the Theory of Queues, Oxford Univ. Press, 1962.
%
% See also QSYS_GM1, QSYS_PHMC, QSYS_MMK
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = []; tPoints = []; pct = []; nmax = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'lambda', lambda = varargin{i+1};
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
if isa(LA, 'Distribution')
    lst = @(s) LA.evalLST(s);
    if isempty(lambda)
        lambda = 1 / LA.getMean();
    end
elseif isa(LA, 'function_handle')
    lst = LA;
    if isempty(lambda)
        line_error(mfilename, 'with an LST handle the arrival rate must be given with ''lambda''');
    end
else
    line_error(mfilename, 'the interarrival law must be a Distribution or an LST function handle');
end
if ~isscalar(mu) || mu <= 0
    line_error(mfilename, 'mu must be a positive scalar');
end
if ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error(mfilename, 'c must be a positive integer');
end
A = lambda / mu;
if A >= c
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: lambda/(c mu) = %g >= 1', A/c));
end
g = @(w) real(lst(c*mu*(1 - w))) - w;
d = 1e-3;
while g(1 - d) >= 0 && d > 1e-15
    d = d / 10;
end
if g(1 - d) >= 0
    line_error('LINE:numerical:Root', mfilename, 'could not bracket the root omega in (0,1)');
end
omega = fzero(g, [0, 1 - d], optimset('TolX', 1e-16));

% Boundary constants
gj = arrayfun(@(j) real(lst(j*mu)), 1:c);
Cj = cumprod(gj ./ (1 - gj));
terms = zeros(1, c);
for j = 1:c
    terms(j) = nchoosek_r(c, j) * gimc_ratio(lst, mu, c, j, omega, gj(j)) / (Cj(j) * (1 - gj(j)));
end
D = 1 / (1/(1 - omega) + sum(terms));
Un = zeros(1, c);                    % Un(n+1) = U_n, n = 0..c-1
Cn = [1, Cj];
for nn = 0:c-1
    Un(nn+1) = D * Cn(nn+1) * sum(terms(nn+1:c));
end
if isempty(nmax)
    nmax = c + max(1, ceil(log(1e-14 * (1 - omega)) / log(max(omega, realmin))));
end
nmax = max(nmax, c);
Pi = zeros(1, nmax + 1);             % Pi(n+1) = Pi_n
for nn = 0:nmax
    if nn >= c - 1
        Pi(nn+1) = D * omega^(nn - c);
    else
        s = 0;
        for ii = nn:c-1
            s = s + (-1)^(ii - nn) * nchoosek_r(ii, nn) * Un(ii+1);
        end
        Pi(nn+1) = s;
    end
end
PiTot = sum(Pi(1:c-1)) + D * omega^(-1) / (1 - omega);   % exact tail from c-1
if ~(abs(PiTot - 1) <= 1e-8) || any(Pi(1:max(c-1,1)) < -1e-10)   % NaN fails too
    line_error('LINE:numerical:Cancellation', mfilename, sprintf(['the arrival distribution does not ' ...
        'normalize (sum = %.12g): the alternating sums lost accuracy at c = %d'], PiTot, c));
end
Pi = max(Pi, 0);

% Time-stationary distribution
Pn = zeros(1, nmax + 1);
for nn = 1:nmax
    Pn(nn+1) = A * Pi(nn) / min(nn, c);
end
% P_0 from the exact tail: sum_{n>=1} P_n = A [sum_{j=1}^{c-1} Pi_{j-1}(1/j - 1/c) + 1/c]
jj = 1:c-1;
Pn(1) = 1 - A/c - A * sum(Pi(jj) .* (1./jj - 1/c));

% Waiting time
PW = D / (1 - omega);
theta = c * mu * (1 - omega);
EW = PW / theta;
EW2 = 2 * PW / theta^2;
VW = EW2 - EW^2;
% Queue length: P_n = (A/c) D omega^(n-1-c) for n > c
tailc = (A/c) * D;                  % P_{c+1+k} = tailc * omega^k
EQ = tailc / (1 - omega)^2;
EQ2 = tailc * (1 + omega) / (1 - omega)^3;
m = c + 1;
n0 = 0:c;
EN2 = (n0.^2) * Pn(1:c+1)' + tailc * (m^2/(1 - omega) + 2*m*omega/(1 - omega)^2 + omega*(1 + omega)/(1 - omega)^3);
EN = EQ + A;

result = struct();
result.meanQueueLength = EN;
result.varQueueLength = EN2 - EN^2;
result.meanQueueLengthQ = EQ;
result.varQueueLengthQ = EQ2 - EQ^2;
result.meanWaitingTime = EW;
result.varWaitingTime = VW;
result.meanSojournTime = EW + 1/mu;
result.varSojournTime = VW + 1/mu^2;
result.probWait = PW;
result.condMeanWaitingTime = 1 / theta;
result.throughput = lambda;
result.utilization = A / c;
result.omega = omega;
result.queueLengthDist = Pn;
result.arrivalDist = Pi;
Wccdf = @(t) (t < 0) + (t >= 0) .* PW .* exp(-theta*t);
Tccdf = @(t) sojourn_ccdf(t, PW, theta, mu);
if ~isempty(tPoints)
    result.tPoints = tPoints;
    result.waitingTimeCdf = 1 - Wccdf(tPoints);
    result.sojournTimeCdf = 1 - arrayfun(Tccdf, tPoints);
end
if ~isempty(pct)
    result.percentiles = pct;
    result.waitingTimePercentile = max(0, log(PW ./ (1 - pct/100)) / theta);
    hi = 50 / min(mu, theta);
    result.sojournTimePercentile = arrayfun(@(r) ccdf_inverse(Tccdf, 1 - r/100, hi), pct);
end
result.analyzer = sprintf('exact:GI/M/%d', c);
end

function R = gimc_ratio(lst, mu, c, j, omega, gjj)
% R_j = (c(1-g_j) - j)/(c(1-omega) - j) of the Takacs boundary constants.
% With eps = c(1-omega) - j the numerator is eps + c(omega - g_j), and
% omega = LST(mu(j+eps)), g_j = LST(mu j), so R_j = 1 + c(LST(mu(j+eps)) - LST(mu j))/eps.
% When c(1-omega) is an integer j both factors vanish together (g_j = omega) and
% the quotient is 0/0; the singularity is removable, with limit 1 + c mu LST'(mu j).
% Near it both factors are rounding noise, so for |eps| < 1e-5 the second-order
% expansion 1 + c mu L' + c mu^2 eps L''/2 is used, with L' from a five-point and
% L'' from a three-point central difference at step 1e-3 mu j.
ep = c*(1 - omega) - j;
if abs(ep) >= 1e-5
    R = (c*(1 - gjj) - j) / ep;
    return
end
s0 = j*mu;
h = 1e-3*s0;
L = @(s) real(lst(s));
l1 = (L(s0 - 2*h) - 8*L(s0 - h) + 8*L(s0 + h) - L(s0 + 2*h)) / (12*h);
l2 = (L(s0 - h) - 2*gjj + L(s0 + h)) / h^2;
R = 1 + c*mu*l1 + c*mu^2*ep*l2/2;
end

function v = sojourn_ccdf(t, PW, theta, mu)
% P(W + S > t), W = 0 w.p. 1-PW, else Exp(theta); S ~ Exp(mu)
if t < 0
    v = 1;
    return
end
if abs(theta - mu) > 1e-12 * mu
    G = PW * mu / (mu - theta);     % = D/((1-omega)(1 - c(1-omega)))
    v = (1 - G) * exp(-mu*t) + G * exp(-theta*t);
else
    v = (1 + PW*mu*t) * exp(-mu*t);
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

function v = nchoosek_r(n, k)
v = exp(gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1));
if v < 2^52
    v = round(v);
end
end
