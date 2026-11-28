function [W, rho_total] = qsys_mg1_setf(lambda, mu, cs)
% QSYS_MG1_SETF Compute mean response time for M/G/1/SETF queue
%
% [W, RHO] = QSYS_MG1_SETF(LAMBDA, MU, CS) computes the mean response time
% for each job class in an M/G/1 queue with SETF (Shortest Elapsed Time
% First) scheduling.
%
% SETF is the non-preemptive version of FB/LAS (Feedback/Least Attained
% Service). Under SETF:
% - Jobs are ordered by their attained service (elapsed processing time)
% - The job with the least attained service has highest priority
% - However, once a job begins service, it runs to completion (non-preemptive)
%
% The difference from FB/LAS is that arriving jobs with less attained service
% must wait until the currently serving job completes, rather than preempting it.
%
% A job that waits under SETF has never been served (service is never
% interrupted), so every waiting job has attained service 0 and the ranking
% reduces to the tie break, arrival order. SETF on a single server is
% therefore FCFS, and the per-class mean response time is the exact M/G/1
% Pollaczek-Khinchine value for any size law:
%
%   E[T_k]^SETF = lambda*E[X^2]/(2*(1-rho)) + E[S_k]
%
% with E[X^2] = sum_i (lambda_i/lambda) (1+cs_i^2)/mu_i^2. This is also what
% SolverLDES simulates (attained-service comparator, FCFS tie break).
%
% This function used to return E[T(x)]^FB + E[R]/(1-rho_x) evaluated at the
% single size x = 1/mu_k, which is neither a class mean nor SETF: on M/M/1
% with lambda=1, mu=2 it gave 1.6033 against the exact 1/(mu-lambda) = 1.
%
% PARAMETERS:
%   lambda : Vector of arrival rates per class
%   mu     : Vector of service rates per class
%   cs     : Vector of coefficients of variation per class
%
% RETURNS:
%   W   : Vector of mean response times per class
%   rho : Overall system utilization (modified for Little's law)
%
% REFERENCES:
%   - M. Nuyens and A. Wierman, "The Foreground-Background queue: A survey",
%     Performance Evaluation, 2008.
%   - A. Wierman and M. Harchol-Balter, "Classifying scheduling policies with
%     respect to unfairness in an M/GI/1", SIGMETRICS 2003.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% Ensure inputs are column vectors
lambda = reshape(lambda, [], 1);
mu = reshape(mu, [], 1);
cs = reshape(cs, [], 1);

% Validate input lengths
if ~isequal(length(lambda), length(mu), length(cs))
    error('qsys_mg1_setf:InvalidInput', ...
        'lambda, mu, and cs must have the same length');
end

% Validate positive values
if any(lambda <= 0) || any(mu <= 0) || any(cs < 0)
    error('qsys_mg1_setf:InvalidInput', ...
        'lambda and mu must be positive, cs must be non-negative');
end

K = length(lambda);

% Compute per-class utilizations
rho_i = lambda ./ mu;

% Overall utilization
rho_total = sum(rho_i);

% Stability check
if rho_total >= 1
    error('qsys_mg1_setf:UnstableSystem', ...
        sprintf('System is unstable: utilization rho = %g >= 1', rho_total));
end

% FCFS (Pollaczek-Khinchine) mean response time per class
lambda_total = sum(lambda);
E_X2 = sum((lambda / lambda_total) .* (1 + cs.^2) ./ mu.^2);
W = lambda_total * E_X2 / (2 * (1 - rho_total)) + 1 ./ mu;

% Compute rhohat = Q/(1+Q) to match qsys convention
Q = sum(lambda .* W);
rho_total = Q / (1 + Q);

end
