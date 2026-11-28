function [W, rho_total] = qsys_mg1_lrpt(lambda, mu, cs)
% QSYS_MG1_LRPT Compute mean response time for M/G/1/LRPT queue
%
% [W, RHO] = QSYS_MG1_LRPT(LAMBDA, MU, CS) computes the mean response time
% for each job class in an M/G/1 queue with Longest Remaining Processing
% Time (LRPT) scheduling.
%
% Under LRPT, the job with the longest remaining processing time receives
% exclusive service. This is a remaining-size based policy that favors
% large jobs.
%
% For LRPT, the slowdown for a job of size x is given by
% (Section 3.2 of Wierman-Harchol-Balter 2003):
%
%   E[S(x)]^LRPT = 1/(1-rho) + lambda*E[X^2]/(2*x*(1-rho)^2)
%   E[T(x)]^LRPT = x * E[S(x)]^LRPT
%
% E[T(x)] depends on the size law only through E[X^2], so integrating it over
% class k sizes gives the exact closed form for ANY service distribution:
%
%   E[T_k]^LRPT = E[S_k]/(1-rho) + lambda*E[X^2]/(2*(1-rho)^2)
%
% with E[X^2] = sum_i (lambda_i/lambda) (1+cs_i^2)/mu_i^2. Since
% 1/(1-rho)^2 > 1/(1-rho), LRPT is never below FCFS.
%
% CLASSIFICATION (Wierman-Harchol-Balter 2003):
%   LRPT is "Always Unfair" - it favors large jobs at the expense of
%   small jobs.
%
% PARAMETERS:
%   lambda : Vector of arrival rates per class
%   mu     : Vector of service rates per class
%   cs     : Vector of coefficients of variation per class (cs=1 for exponential)
%
% RETURNS:
%   W   : Vector of mean response times per class
%   rho : Overall system utilization (modified for Little's law)
%
% REFERENCES:
%   - A. Wierman and M. Harchol-Balter, "Classifying scheduling policies with
%     respect to unfairness in an M/GI/1", SIGMETRICS 2003, Section 3.2.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% Ensure inputs are column vectors
lambda = reshape(lambda, [], 1);
mu = reshape(mu, [], 1);
cs = reshape(cs, [], 1);

% Validate input lengths
if ~isequal(length(lambda), length(mu), length(cs))
    error('qsys_mg1_lrpt:InvalidInput', ...
        'lambda, mu, and cs must have the same length');
end

% Validate positive values
if any(lambda <= 0) || any(mu <= 0) || any(cs < 0)
    error('qsys_mg1_lrpt:InvalidInput', ...
        'lambda and mu must be positive, cs must be non-negative');
end

K = length(lambda);

% Overall utilization
rho_total = sum(lambda ./ mu);

% Stability check
if rho_total >= 1
    error('qsys_mg1_lrpt:UnstableSystem', ...
        sprintf('System is unstable: utilization rho = %g >= 1', rho_total));
end

% Exact closed form for any size law. The former exponential branch integrated
% the same expression numerically up to 20/mu_k only (relative error ~4e-8),
% and the former general branch was a class-based preemptive priority formula
% that ignored cs and could return values below FCFS (cs = [2 0.5] gave
% W = [1.25 1.0288] against the exact [2.8328 2.0636]).
lambda_total = sum(lambda);
E_X2 = sum((lambda / lambda_total) .* (1 + cs.^2) ./ mu.^2);
W = (1 ./ mu) / (1 - rho_total) + lambda_total * E_X2 / (2 * (1 - rho_total)^2);

% Compute rhohat = Q/(1+Q) to match qsys convention
Q = sum(lambda .* W);
rho_total = Q / (1 + Q);

end
