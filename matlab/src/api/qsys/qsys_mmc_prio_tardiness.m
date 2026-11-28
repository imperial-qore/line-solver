function [Tard, Ptard, res] = qsys_mmc_prio_tardiness(lambda, mu, c, d, type, method)
% QSYS_MMC_PRIO_TARDINESS Exact expected tardiness in a priority M/M/c queue.
%
% [TARD, PTARD, RES] = QSYS_MMC_PRIO_TARDINESS(LAMBDA, MU, C, D, TYPE, METHOD)
% returns, per class, the stationary expected tardiness E[(T_i - D_i)^+] and
% the tardiness probability P(T_i > D_i) of the response time T_i of a
% multiclass M/M/C queue with a common exponential service rate MU, FCFS
% order within each class and static priorities, class 1 highest.
%
% Inputs:
%   LAMBDA - per-class Poisson arrival rates, in priority order
%   MU     - common service rate (scalar)
%   C      - number of servers (positive integer)
%   D      - due date (quoted lead time), scalar or one per class; Inf
%            means no due date and gives zero tardiness
%   TYPE   - 'np' head-of-line non-preemptive (default) or 'pr' preemptive
%            resume, where an arrival preempts the lowest-priority job in
%            service and the preempted job rejoins the head of its class
%   METHOD - numerical Laplace inversion: 'euler' (default), 'talbot',
%            'gaver-stehfest', 'cme' or 'weeks', see LAPLACE_INVERT
%
% Outputs:
%   TARD  - per-class expected tardiness (column)
%   PTARD - per-class tardiness probability P(T_i > D_i) (column)
%   RES   - struct with meanSojournTime, tardiness, probTardy, dueDate,
%           type, method, analyzer
%
% Method. Following Hafizoglu, Gel and Keskinocak (2013), the response time
% of a class-i order that finds all servers busy is the service time plus
% q+1 busy periods of an M/M/1 queue with arrival rate LAMBDA_BAR (the
% higher-priority rate) and service rate C*MU, with LST
%   g(s) = 2 C MU / (s + a + sqrt((s+a)^2 - 4 LAMBDA_BAR C MU)),
% a = LAMBDA_BAR + C MU (Theorem 2); under preemption the in-service states
% solve the tridiagonal system of Theorem 4. Mixing these state-conditional
% transforms over the stationary state seen by a Poisson arrival gives:
%   NP: q is geometric with ratio SIGMA_i = sum_{j<=i} LAMBDA_j/(C MU) given
%       all servers busy, which happens with the Erlang C probability, so
%       f_i(s) = MU/(s+MU) (1 - P_C + P_C (1-SIGMA_i) g(s)/(1 - SIGMA_i g(s)));
%   PR: the class <= i jobs form an M/M/C queue with rate sum_{j<=i} LAMBDA_j
%       and the transform is the mixture of the Theorem 4 / eq. (17)
%       transforms over its stationary distribution.
% Tardiness and its probability are the inverses at D of
% (s E[T] - 1 + f(s))/s^2 and (1 - f(s))/s. The top class (and any class
% with no higher-priority traffic) uses the closed form of the hypo-
% exponential response time. Mean response times equal QSYS_MMC_PRIO for
% TYPE='np'.
%
% Reference: E. Hafizoglu, E.S. Gel, P. Keskinocak, Expected tardiness
% computations in multiclass priority M/M/c queues, INFORMS Journal on
% Computing 25(2):364-376, 2013.
%
% See also QSYS_MMC_PRIO_ETA, QSYS_MMC_PRIO, LAPLACE_INVERT
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 5 || isempty(type)
    type = 'np';
end
if nargin < 6 || isempty(method)
    method = 'euler';
end
lambda = reshape(lambda, [], 1);
R = length(lambda);
if R == 0 || any(lambda <= 0) || ~isscalar(mu) || mu <= 0
    line_error('LINE:input:Argument', mfilename, 'lambda must be positive and mu a positive scalar');
end
if ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error('LINE:input:Argument', mfilename, 'c must be a positive integer');
end
d = reshape(d, [], 1);
if isscalar(d)
    d = repmat(d, R, 1);
end
if length(d) ~= R || any(isnan(d))
    line_error('LINE:input:Argument', mfilename, 'd must be a scalar or one due date per class');
end
preemptive = qsys_mmc_prio_tardiness_type(type);
Lam = cumsum(lambda);
A = Lam(end) / mu;
if A >= c
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: lambda/(c mu) = %g >= 1', A/c));
end

Tard = zeros(R, 1);
Ptard = zeros(R, 1);
S = zeros(R, 1);
PcAll = erlangc(c, A);
for i = 1:R
    lb = Lam(i) - lambda(i);
    if i == 1
        lb = 0;
    end
    if preemptive
        a = Lam(i) / mu;
        rho = Lam(i) / (c * mu);
        pv = zeros(c+1, 1);   % unnormalised M/M/c probabilities of 0..c
        pv(1) = 1;
        for v = 1:c
            pv(v+1) = pv(v) * a / v;
        end
        Z = sum(pv(1:c)) + pv(c+1) / (1 - rho);
        pv = pv / Z;
        Pc = pv(c+1) / (1 - rho);   % Erlang C at load Lam(i)
        if lb == 0
            [S(i), Tard(i), Ptard(i)] = exp_mix_tard(mu, c*mu - Lam(i), Pc, d(i));
            continue
        end
        Sv = pr_means(lb, mu, c);
        S(i) = pv(1:c)' * Sv + pv(c+1) / (1 - rho) * Sv(c) + pv(c+1) / ((c*mu - lb) * (1 - rho)^2);
        F = @(s) pr_stationary_lst(s, lb, mu, c, rho, pv);
    else
        sig = Lam(i) / (c * mu);
        if lb == 0
            [S(i), Tard(i), Ptard(i)] = exp_mix_tard(mu, c*mu - Lam(i), PcAll, d(i));
            continue
        end
        S(i) = 1/mu + PcAll / ((1 - sig) * (c*mu - lb));
        F = @(s) mu / (s + mu) * (1 - PcAll + PcAll * (1 - sig) * busy_lst(s, lb, c*mu) / (1 - sig * busy_lst(s, lb, c*mu)));
    end
    [Tard(i), Ptard(i)] = invert_tard(F, S(i), d(i), method);
end
if nargout > 2
    if preemptive
        tstr = 'pr';
    else
        tstr = 'np';
    end
    res = struct('meanSojournTime', S, 'tardiness', Tard, 'probTardy', Ptard, ...
        'dueDate', d, 'type', tstr, 'method', method, ...
        'analyzer', sprintf('exact:M/M/%d-prio-%s-tardiness', c, tstr));
end
end

function preemptive = qsys_mmc_prio_tardiness_type(type)
switch lower(type)
    case {'np', 'hol', 'nonpreemptive', 'non-preemptive'}
        preemptive = false;
    case {'pr', 'prpr', 'preemptive', 'fcfsprprio'}
        preemptive = true;
    otherwise
        line_error('LINE:input:Argument', 'qsys_mmc_prio_tardiness', sprintf('unknown priority type ''%s'', use ''np'' or ''pr''', type));
end
end

function C = erlangc(c, A)
B = 1;
for k = 1:c
    B = A * B / (k + A * B);
end
C = c * B / (c - A * (1 - B));
end

function g = busy_lst(s, lb, cmu)
% LST of the busy period of an M/M/1 queue with rates lb and cmu, in the
% conjugate form that is stable for large |s| and exact at lb = 0.
a = lb + cmu;
b = 2 * sqrt(lb * cmu);
g = 2 * cmu / (s + a + sqrt(s + a - b) * sqrt(s + a + b));
end

function f = pr_state_lst(s, lb, mu, c)
% Theorem 4: transforms f_0..f_{c-1} of the response time of an order that
% starts service with v = 0..c-1 class <= i orders ahead of it.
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
% Mean response times S_0..S_{c-1} of the Theorem 4 states.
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

function F = pr_stationary_lst(s, lb, mu, c, rho, pv)
f = pr_state_lst(s, lb, mu, c);
g = busy_lst(s, lb, c*mu);
F = pv(1:c).' * f + pv(c+1) * g * f(c) / (1 - rho * g);
end

function [S, T, P] = exp_mix_tard(mu, theta, Pc, d)
% T = X + B*Y with X ~ Exp(mu), Y ~ Exp(theta), B ~ Bernoulli(Pc).
S = 1/mu + Pc / theta;
if d <= 0
    T = S - d;
    P = 1;
    return
elseif isinf(d)
    T = 0;
    P = 0;
    return
end
delta = theta - mu;
if delta == 0
    E1 = d;
else
    E1 = -expm1(-delta * d) / delta;
end
emd = exp(-mu * d);
T = (1 - Pc) * emd / mu + Pc * (emd / mu + emd * (1 + mu * E1) / theta);
P = (1 - Pc) * emd + Pc * emd * (1 + mu * E1);
end

function [T, P] = invert_tard(F, S, d, method)
if d <= 0
    T = S - d;
    P = 1;
    return
elseif isinf(d)
    T = 0;
    P = 0;
    return
end
T = laplace_invert(@(s) (s * S - 1 + F(s)) / s^2, d, method);
P = laplace_invert(@(s) (1 - F(s)) / s, d, method);
T = min(max(T, 0), S);
P = min(max(P, 0), 1);
end
