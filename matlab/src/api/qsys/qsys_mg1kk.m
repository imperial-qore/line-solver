function result = qsys_mg1kk(alpha, K, svc, ES, meansonly)
% QSYS_MG1KK Exact analysis of the finite-source M/G/1/K/K (machine repair) queue.
%
% RESULT = QSYS_MG1KK(ALPHA, K, SVC) analyzes K sources, each operating for an
% exponential time of rate ALPHA before requesting service, and one FCFS
% server with a general service time S given by the Distribution SVC (its
% evalLST and getMean are used).
%
% RESULT = QSYS_MG1KK(ALPHA, K, LST, ES) gives the service law as a function
% handle LST(s) = E[exp(-s S)] and its mean ES.
%
% RESULT = QSYS_MG1KK(ALPHA, K, SVC, ES, MEANSONLY) with MEANSONLY true skips
% the departure-epoch chain below (ES may be [] when SVC is a Distribution).
% The means are the Takacs sum and never read the chain, so a caller wanting
% only them (the MVA finite-source analyzer) pays O(K) rather than O(K^3) and
% gets no accuracy warning; queueLengthDist, arrivalDist and varQueueLength
% are then NaN, as when the chain is withdrawn.
%
% Utilization (Takacs 1962): with B_0 = 1, B_n = prod_{i=1}^{n} (1 - LST(i ALPHA))/LST(i ALPHA),
%
%   P_0 = [1 + K ALPHA ES sum_{n=0}^{K-1} binom(K-1,n) B_n]^-1,
%
% throughput X = (1 - P_0)/ES, and the cycle relations give
% E[T] = K/X - 1/ALPHA, E[N] = X E[T], E[W] = E[T] - ES, E[Q] = X E[W].
%
% The number at the facility left behind by a departure is the Markov chain
% embedded at departure epochs: during a service started with j >= 1 at the
% facility, each of the K-j operating sources requests service with
% probability 1 - exp(-ALPHA S), so the number of arrivals has law
%   a_n(i) = binom(n,i) sum_{l=0}^{i} (-1)^l binom(i,l) LST(ALPHA (n-i+l)).
% Its stationary law equals the arrival-epoch law Pi_n (n = 0..K-1), and the
% time-stationary law follows from the arrival rate (K-n) ALPHA P_n in state n:
%   P_n = X Pi_n / ((K-n) ALPHA),  n < K,   P_K = 1 - sum_{n<K} P_n.
% The alternating sum loses accuracy as K grows and at light load; the
% distribution is checked against the Takacs P_0 and, if they part, a warning
% is issued and queueLengthDist, arrivalDist and varQueueLength are NaN. The
% means come from the Takacs sum of positive terms and are returned regardless.
%
% Returns a struct with fields:
%   meanQueueLength, varQueueLength, meanQueueLengthQ, meanWaitingTime,
%   meanSojournTime, throughput, utilization (= 1 - P_0), meanOperating,
%   queueLengthDist ([P_0..P_K]), arrivalDist ([Pi_0..Pi_{K-1}]), analyzer
%
% Example:
%   r = qsys_mg1kk(0.1, 5, Erlang.fitMeanAndOrder(1, 2));
%
% References:
%   L. Takacs, Introduction to the Theory of Queues, Oxford Univ. Press, 1962.
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Sec. 3.7 (Table 11).
%
% See also QSYS_MMCKK, QSYS_MG1, QSYS_DDCKK
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isnumeric(alpha) || ~isscalar(alpha) || ~isreal(alpha) || alpha <= 0
    line_error(mfilename, 'alpha must be a positive real scalar');
end
if ~isnumeric(K) || ~isscalar(K) || K < 1 || floor(K) ~= K
    line_error(mfilename, 'K must be a positive integer');
end
if nargin < 5 || isempty(meansonly)
    meansonly = false;
end
if isa(svc, 'Distribution')
    lst = @(s) svc.evalLST(s);
    ES = svc.getMean();
elseif isa(svc, 'function_handle')
    if nargin < 4 || ~isscalar(ES) || ES <= 0
        line_error(mfilename, 'with an LST handle the mean service time ES must be given');
    end
    lst = svc;
else
    line_error(mfilename, 'svc must be a Distribution or an LST function handle');
end

Bs = zeros(1, K+1);              % Bs(k+1) = LST(k*alpha), k = 0..K
for k = 0:K
    Bs(k+1) = real(lst(k*alpha));
end

% Takacs utilization
cK = binomRow(K-1);              % cK(n+1) = binom(K-1, n)
Bn = 1; S = 1;                   % n = 0 term
for nn = 1:K-1
    Bn = Bn * (1 - Bs(nn+1)) / Bs(nn+1);
    S = S + cK(nn+1) * Bn;
end
P0 = 1 / (1 + K*alpha*ES*S);
X = (1 - P0) / ES;
ET = K/X - 1/alpha;
EW = ET - ES;

result = struct();
result.meanQueueLength = X * ET;
result.varQueueLength = NaN;
result.meanQueueLengthQ = X * EW;
result.meanWaitingTime = EW;
result.meanSojournTime = ET;
result.throughput = X;
result.utilization = 1 - P0;
result.meanOperating = K - X * ET;
result.queueLengthDist = NaN(1, K+1);
result.arrivalDist = NaN(1, K);
result.analyzer = sprintf('exact:M/G/1/%d/%d', K, K);
if meansonly
    return
end

% Departure-epoch embedded chain on {0..K-1}; binomial rows 0..K-1 once
C = cell(1, K);
for nn = 0:K-1
    C{nn+1} = binomRow(nn);
end
P = zeros(K, K);
for j = 0:K-1
    if j == 0
        nop = K - 1; base = 0;
    else
        nop = K - j; base = j - 1;
    end
    for i = 0:nop
        acc = 0;
        for l = 0:i
            acc = acc + (-1)^l * C{i+1}(l+1) * Bs(nop-i+l+1);
        end
        P(j+1, base+i+1) = P(j+1, base+i+1) + C{nop+1}(i+1) * acc;
    end
end
P = max(P, 0);
P = P ./ sum(P, 2);
A = [P' - eye(K); ones(1, K)];
b = [zeros(K, 1); 1];
Pi = (A \ b)';

pn = zeros(1, K+1);
pn(1:K) = X * Pi ./ ((K - (0:K-1)) * alpha);
pn(K+1) = 1 - sum(pn(1:K));
if abs(pn(1) - P0) > 1e-6 * max(P0, 1e-12) || pn(K+1) < -1e-9
    % the means above are the Takacs sum of positive terms and do not read
    % the chain, so only the distribution is withdrawn
    line_warning(mfilename, sprintf(['the embedded-chain distribution disagrees with the Takacs P_0 ' ...
        '(%g vs %g): the alternating arrival sums lost accuracy at K=%d; queueLengthDist, arrivalDist ' ...
        'and varQueueLength are returned as NaN, the means are unaffected.\n'], pn(1), P0, K));
    pn = NaN(1, K+1);
    Pi = NaN(1, K);
else
    pn(K+1) = max(pn(K+1), 0);
end

n = 0:K;
result.varQueueLength = (n.^2) * pn(:) - (n * pn(:))^2;
result.queueLengthDist = pn;
result.arrivalDist = Pi;
end

function c = binomRow(n)
% C = BINOMROW(N) The row binom(N, 0..N) by C(N,k) = C(N,k-1) (N-k+1)/k, each
% entry rounded to the integer it is while that integer is exact in double.
% While C(N,k-1)(N-k+1) < 2^53 every step is exact, so this is the integer row
% without a gammaln triple per entry (and without its rounding error).
c = ones(1, n+1);
for k = 1:n
    v = c(k) * (n - k + 1) / k;
    if v < 2^52
        v = round(v);
    end
    c(k+1) = v;
end
end
