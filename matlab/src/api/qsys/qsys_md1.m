function result = qsys_md1(lambda, mu, varargin)
% QSYS_MD1 Exact analysis of the M/D/1 queue.
%
% RESULT = QSYS_MD1(LAMBDA, MU) analyzes Poisson arrivals of rate LAMBDA and
% a constant service time 1/MU, rho = LAMBDA/MU < 1. The moments follow from
% the Pollaczek-Khinchine formulas with E[S^k] = MU^-k:
%
%   E[W] = rho/(2 MU (1-rho)),   E[W^2] = 2 E[W]^2 + rho/(3 MU^2 (1-rho)),
%   E[Q] = rho^2/(2(1-rho)),     E[N] = E[Q] + rho,   Var(T) = Var(W).
%
% The queue-length law is computed with the level-crossing recursion of the
% embedded chain, which avoids the alternating closed form:
%   P_0 = 1 - rho,  P_n a_0 = P_0 Abar_{n-1} + sum_{j=1}^{n-1} P_j Abar_{n-j},
% with a_i = exp(-rho) rho^i/i! and Abar_k = sum_{i>k} a_i.
%
% Options:
%   'nmax', NMAX - length of queueLengthDist (default: until the remaining
%                  mass is below 1e-14, at most 100000 terms)
%
% Returns a struct with fields:
%   meanQueueLength, varQueueLength, meanQueueLengthQ, varQueueLengthQ,
%   meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
%   probWait (rho), condMeanWaitingTime, throughput, utilization,
%   queueLengthDist ([P_0 ...]), analyzer
%
% References:
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Table 18.
%   M. Zukerman, Introduction to Queueing Theory and Stochastic Teletraffic
%   Models, arXiv:1307.2968, 2025, Sec. 16.3.
%
% See also QSYS_MG1, QSYS_MER1, QSYS_MH21
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

nmax = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'nmax', nmax = varargin{i+1};
        otherwise
            line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
if ~isscalar(lambda) || lambda <= 0 || ~isscalar(mu) || mu <= 0
    line_error(mfilename, 'lambda and mu must be positive scalars');
end
rho = lambda / mu;
if rho >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
end
[~, ~, m] = qsys_mg1(lambda, mu, 0, 'ES3', 1/mu^3);

cap = 100000;
if ~isempty(nmax)
    cap = nmax;
end
P = zeros(1, cap + 1);
P(1) = 1 - rho;
a0 = exp(-rho);
% Abar_k = P(Poisson(rho) > k) via the regularized gamma function
Abar = @(k) gammainc(rho, k + 1, 'lower');
Ab = zeros(1, cap + 1);              % Ab(k+1) = Abar_k
for k = 0:cap
    Ab(k+1) = Abar(k);
    if Ab(k+1) == 0
        break
    end
end
mass = P(1);
last = cap;
for n = 1:cap
    s = P(1) * Ab(n);
    for j = 1:n-1
        if Ab(n-j+1) == 0
            continue
        end
        s = s + P(j+1) * Ab(n-j+1);
    end
    P(n+1) = s / a0;
    mass = mass + P(n+1);
    if isempty(nmax) && 1 - mass < 1e-14
        last = n;
        break
    end
end
P = P(1:last+1);

result = m;
result.queueLengthDist = P;
result.analyzer = 'exact:M/D/1';
end
