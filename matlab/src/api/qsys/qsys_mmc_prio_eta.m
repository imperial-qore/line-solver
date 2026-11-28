function [Tard, Ptard, S] = qsys_mmc_prio_eta(lambda, mu, c, r, v, q, d, type, method)
% QSYS_MMC_PRIO_ETA Expected tardiness at arrival in a priority M/M/c queue.
%
% [TARD, PTARD, S] = QSYS_MMC_PRIO_ETA(LAMBDA, MU, C, R, V, Q, D, TYPE, METHOD)
% returns the expected tardiness at arrival (ETA) E[(T - D)^+], the
% tardiness probability P(T > D) and the mean response time E[T] of a
% class-R order, conditional on the state it observes on arrival, in a
% multiclass M/M/C queue with common service rate MU, FCFS order within
% each class and static priorities, class 1 highest.
%
% Inputs:
%   LAMBDA - per-class Poisson arrival rates, in priority order; only the
%            higher-priority rate sum(LAMBDA(1:R-1)) enters the result
%   MU     - common service rate (scalar)
%   C      - number of servers (positive integer)
%   R      - class of the arriving order
%   V      - TYPE='np': total number of orders in the system on arrival
%            (the paper's v0); TYPE='pr': number of class <= R orders in the
%            system on arrival (the paper's v_bar_i)
%   Q      - TYPE='np' only: number of class <= R orders waiting in queue
%            on arrival (the paper's q_bar_i), used when V >= C; ignored
%            for TYPE='pr'
%   D      - quoted lead time, scalar or array; the outputs have its size
%   TYPE   - 'np' non-preemptive (default) or 'pr' preemptive resume
%   METHOD - Laplace inversion method, see LAPLACE_INVERT (default 'euler')
%
% Classes with no higher-priority traffic (R = 1, or a single class) use
% the closed form of Theorem 1: the response time is Exp(MU) plus an
% Erlang(K, C*MU) wait, evaluated as positive Poisson series. Otherwise the
% transform of Theorem 2 (TYPE='np') or of Theorem 4 and eq. (17)
% (TYPE='pr') is inverted numerically.
%
% Reference: E. Hafizoglu, E.S. Gel, P. Keskinocak, Expected tardiness
% computations in multiclass priority M/M/c queues, INFORMS Journal on
% Computing 25(2):364-376, 2013.
%
% See also QSYS_MMC_PRIO_TARDINESS, LAPLACE_INVERT
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 6 || isempty(q)
    q = 0;
end
if nargin < 8 || isempty(type)
    type = 'np';
end
if nargin < 9 || isempty(method)
    method = 'euler';
end
lambda = reshape(lambda, [], 1);
if isempty(lambda) || any(lambda < 0) || ~isscalar(mu) || mu <= 0
    line_error('LINE:input:Argument', mfilename, 'lambda must be nonnegative and mu a positive scalar');
end
if ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error('LINE:input:Argument', mfilename, 'c must be a positive integer');
end
if ~isscalar(r) || r < 1 || r > length(lambda) || floor(r) ~= r
    line_error('LINE:input:Argument', mfilename, 'r must be a class index of lambda');
end
if ~isscalar(v) || v < 0 || floor(v) ~= v || ~isscalar(q) || q < 0 || floor(q) ~= q
    line_error('LINE:input:Argument', mfilename, 'v and q must be nonnegative integers');
end
if any(isnan(d(:)))
    line_error('LINE:input:Argument', mfilename, 'd must not be NaN');
end
switch lower(type)
    case {'np', 'hol', 'nonpreemptive', 'non-preemptive'}
        preemptive = false;
    case {'pr', 'prpr', 'preemptive', 'fcfsprprio'}
        preemptive = true;
    otherwise
        line_error('LINE:input:Argument', mfilename, sprintf('unknown priority type ''%s'', use ''np'' or ''pr''', type));
end
lb = sum(lambda(1:r-1));
if lb >= c * mu
    line_error('LINE:input:Unstable', mfilename, sprintf('higher-priority load %g >= 1', lb/(c*mu)));
end

% K = number of busy periods (exponential C*MU phases when lb = 0) to wait.
if preemptive
    K = max(v - c + 1, 0);
else
    if v <= c - 1
        K = 0;
    else
        K = q + 1;
    end
end

Tard = zeros(size(d));
Ptard = zeros(size(d));
if lb == 0 || K == 0 && ~preemptive
    S = 1/mu + K / (c*mu - lb);
    for n = 1:numel(d)
        [Tard(n), Ptard(n)] = hypo_tard(K, mu, c*mu, d(n), S);
    end
    return
end
if preemptive
    Sv = pr_means(lb, mu, c);
    if v <= c - 1
        S = Sv(v+1);
        F = @(s) pr_pick(pr_state_lst(s, lb, mu, c), v+1);
    else
        S = Sv(c) + K / (c*mu - lb);
        F = @(s) pr_pick(pr_state_lst(s, lb, mu, c), c) * busy_lst(s, lb, c*mu)^K;
    end
else
    S = 1/mu + K / (c*mu - lb);
    F = @(s) mu / (s + mu) * busy_lst(s, lb, c*mu)^K;
end
for n = 1:numel(d)
    dn = d(n);
    if dn <= 0
        Tard(n) = S - dn;
        Ptard(n) = 1;
    elseif isinf(dn)
        Tard(n) = 0;
        Ptard(n) = 0;
    else
        Tard(n) = min(max(laplace_invert(@(s) (s * S - 1 + F(s)) / s^2, dn, method), 0), S);
        Ptard(n) = min(max(laplace_invert(@(s) (1 - F(s)) / s, dn, method), 0), 1);
    end
end
end

function x = pr_pick(f, k)
x = f(k);
end

function [T, P] = hypo_tard(K, mu, theta, d, S)
% T = Exp(mu) + Erlang(K, theta), theta = C*MU >= mu. With p_j the Poisson
% pmf at y = theta*d, Q_n = sum_{j<n} p_j and w = 1 - mu/theta:
%   P(T > d)      = Q_K + sum_{m>=0} w^m p_{K+m}
%   E[(T - d)^+]  = (sum_{j<K} (K-j) p_j + sum_{m>=0} w^m Q_{K+m+1}) / theta
% All terms are nonnegative, so there is no cancellation.
if d <= 0
    T = S - d;
    P = 1;
    return
elseif isinf(d)
    T = 0;
    P = 0;
    return
end
w = 1 - mu / theta;
if w <= 0
    M = 0;
else
    M = ceil(log(1e-18) / log(w));
end
y = theta * d;
j = (0:(K + M + 1))';
p = exp(-y + j * log(y) - gammaln(j + 1));
Qc = [0; cumsum(p)];          % Qc(n+1) = Q_n
m = (0:M)';
wm = w .^ m;
P = Qc(K+1) + sum(wm .* p(K + m + 1));
T = (sum((K - (0:K-1)') .* p(1:K)) + sum(wm .* Qc(K + m + 2))) / theta;
T = min(max(T, 0), S);
P = min(max(P, 0), 1);
end

function g = busy_lst(s, lb, cmu)
a = lb + cmu;
b = 2 * sqrt(lb * cmu);
g = 2 * cmu / (s + a + sqrt(s + a - b) * sqrt(s + a + b));
end

function f = pr_state_lst(s, lb, mu, c)
M = zeros(c, c);
for v = 0:c-1
    M(v+1, v+1) = s + lb + (v+1) * mu;
    if v < c-1
        M(v+1, v+2) = -lb;
    end
    if v > 0
        M(v+1, v) = -v * mu;
    end
end
M(c, c) = s + lb + c * mu - lb * busy_lst(s, lb, c*mu);
f = M \ (mu * ones(c, 1));
end

function Sv = pr_means(lb, mu, c)
M = zeros(c, c);
for v = 0:c-1
    M(v+1, v+1) = lb + (v+1) * mu;
    if v < c-1
        M(v+1, v+2) = -lb;
    end
    if v > 0
        M(v+1, v) = -v * mu;
    end
end
rhs = ones(c, 1);
M(c, c) = c * mu;
rhs(c) = 1 + lb / (c*mu - lb);
Sv = M \ rhs;
end
