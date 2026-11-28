function [W, Wq, U, Q] = qsys_mxg1(lambda_batch, mu, cs, E_X, E_X2_or_Var_X, varargin)
% QSYS_MXG1 - M^X/G/1 FCFS queue with batch Poisson arrivals
%
% [W, Wq, U, Q] = QSYS_MXG1(LAMBDA_BATCH, MU, CS, E_X, E_X2)
% [W, Wq, U, Q] = QSYS_MXG1(LAMBDA_BATCH, MU, CS, BATCH_SIZES, PMF)
% [W, Wq, U, Q] = QSYS_MXG1(LAMBDA_BATCH, MU, CS, E_X, VAR_X, 'variance')
%
% Exact mean-value solution of the FCFS single-server queue fed by a Poisson
% stream of batches (rate LAMBDA_BATCH) whose jobs have i.i.d. general service
% times with rate MU and coefficient of variation CS (as in QSYS_MG1). Jobs of
% the same batch are served in random order, so the waiting time of an
% ARBITRARY job includes the service of the batch mates queued ahead of it.
%
% Batch-size input forms (same as QSYS_MXM1):
%   1. Moments:   E_X (mean batch size), E_X2 (second raw moment)
%   2. Pmf:       BATCH_SIZES (vector of sizes), PMF (weights, renormalised)
%   3. Variance:  E_X, VAR_X and the trailing flag 'variance'
%
% Outputs:
%   W  - mean response time of an arbitrary job (Wq + 1/MU)
%   Wq - mean waiting time of an arbitrary job
%   U  - server utilization, rho = LAMBDA_BATCH*E[X]/MU
%   Q  - mean number of jobs in the system (Little's law)
%
% With E[S] = 1/MU and E[S^2] = (1+CS^2)/MU^2 (Haverkort 1998, eq. 5.31):
%   Wq = lambda E[X] E[S^2] / (2(1-rho)) + E[X(X-1)] E[S] / (2 E[X] (1-rho))
% CS = 1 gives QSYS_MXM1 and a batch size of 1 gives QSYS_MG1.
%
% Reference: B. R. Haverkort, Performance of Computer Communication Systems:
% A Model-Based Approach, Wiley, 1998, Section 5.4.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin >= 6 && ischar(varargin{1}) && strcmpi(varargin{1}, 'variance')
    E_X2 = E_X2_or_Var_X + E_X^2;
elseif nargin == 5 && isvector(E_X) && length(E_X) > 1
    batch_sizes = E_X(:)';
    pmf = E_X2_or_Var_X(:)';
    if length(batch_sizes) ~= length(pmf)
        line_error('LINE:input:Argument', mfilename, 'Batch sizes and PMF must have the same length');
    end
    if any(pmf < 0) || sum(pmf) <= 0
        line_error('LINE:input:Argument', mfilename, 'The batch-size PMF must be nonnegative with a positive sum');
    end
    pmf = pmf / sum(pmf);
    E_X = sum(batch_sizes .* pmf);
    E_X2 = sum(batch_sizes.^2 .* pmf);
else
    E_X2 = E_X2_or_Var_X;
end

if ~(lambda_batch > 0) || ~(mu > 0) || ~(cs >= 0) || ~isfinite(mu)
    line_error('LINE:input:Argument', mfilename, 'qsys_mxg1 needs lambda_batch > 0, 0 < mu < Inf and cs >= 0');
end
if ~(E_X >= 1) || ~(E_X2 >= E_X^2 * (1 - 1e-12))
    line_error('LINE:input:Argument', mfilename, 'qsys_mxg1 needs a batch size of mean >= 1 with E[X^2] >= E[X]^2');
end

ES = 1 / mu;
ES2 = (1 + cs^2) / mu^2;
lambda = lambda_batch * E_X;  % job arrival rate
rho = lambda * ES;
if rho >= 1
    line_error('LINE:numerical:Instability', mfilename, sprintf('System is unstable: rho = %.6f >= 1', rho));
end

Wq = lambda * ES2 / (2 * (1 - rho)) + (E_X2 - E_X) * ES / (2 * E_X * (1 - rho));
W = Wq + ES;
U = rho;
Q = lambda * W;
end
