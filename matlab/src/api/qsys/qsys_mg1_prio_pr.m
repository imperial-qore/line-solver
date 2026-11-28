function [W, rho, res] = qsys_mg1_prio_pr(lambda, mu, cs, varargin)
% QSYS_MG1_PRIO_PR Exact analysis of the M/G/1 queue with preemptive-resume priorities.
%
% [W, RHO] = QSYS_MG1_PRIO_PR(LAMBDA, MU, CS) returns the per-class mean
% response times of an M/G/1 queue where class 1 has the highest priority and
% a job in service is preempted by any arrival of a higher class, resuming
% later where it stopped. With rho_i = LAMBDA_i/MU_i, sigma_i = sum_{j<=i} rho_j,
% sigma_0 = 0 and E[S_i^2] = (1 + CS_i^2)/MU_i^2,
%
%   E[T_i] = E[S_i]/(1 - sigma_{i-1}) + sum_{j<=i} LAMBDA_j E[S_j^2] / (2 (1 - sigma_{i-1})(1 - sigma_i)).
%
% [W, RHO, RES] = QSYS_MG1_PRIO_PR(..., 'ES3', ES3) also returns the per-class
% response-time variance, which needs the third raw service moments ES3.
%
% Outputs:
%   W   - per-class mean response times (column)
%   RHO - Q/(1+Q) with Q = sum(LAMBDA.*W), as in QSYS_MG1_PRIO
%   RES - struct with meanSojournTime, meanWaitingTime (E[T_i] - E[S_i]),
%         meanQueueLength (per class, Little), utilization (sum rho_i),
%         varSojournTime (with 'ES3'), analyzer
%
% References:
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Table 24.
%   I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015, Sec. 9.2.
%
% See also QSYS_MG1_PRIO, QSYS_MMC_PRIO
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = reshape(lambda, [], 1);
mu = reshape(mu, [], 1);
cs = reshape(cs, [], 1);
if ~isequal(length(lambda), length(mu), length(cs))
    line_error('LINE:input:Argument', mfilename, 'lambda, mu and cs must have the same length');
end
if any(lambda <= 0) || any(mu <= 0) || any(cs < 0)
    line_error('LINE:input:Argument', mfilename, 'lambda and mu must be positive and cs non-negative');
end
ES3 = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'es3'
            ES3 = reshape(varargin{i+1}, [], 1);
        otherwise
            line_error('LINE:input:Argument', mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
R = length(lambda);
ES = 1 ./ mu;
ES2 = (1 + cs.^2) ./ mu.^2;
rho_i = lambda .* ES;
if sum(rho_i) >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', sum(rho_i)));
end
sig = [0; cumsum(rho_i)];          % sig(i) = sigma_{i-1}, sig(i+1) = sigma_i
M2 = [0; cumsum(lambda .* ES2)];   % M2(i+1) = sum_{j<=i} lambda_j E[S_j^2]
W = zeros(R, 1);
for i = 1:R
    W(i) = ES(i)/(1 - sig(i)) + M2(i+1) / (2*(1 - sig(i))*(1 - sig(i+1)));
end
Q = sum(lambda .* W);
rho = Q / (1 + Q);
if nargout > 2
    res = struct();
    res.meanSojournTime = W;
    res.meanWaitingTime = W - ES;
    res.meanQueueLength = lambda .* W;
    res.utilization = sum(rho_i);
    if ~isempty(ES3)
        if length(ES3) ~= R
            line_error('LINE:input:Argument', mfilename, 'ES3 must have one entry per class');
        end
        M3 = [0; cumsum(lambda .* ES3)];
        V = zeros(R, 1);
        for i = 1:R
            a = 1 - sig(i); b = 1 - sig(i+1);
            V(i) = (ES2(i) - ES(i)^2)/a^2 + ES(i)*M2(i)/a^3 + M3(i+1)/(3*a^2*b) ...
                + M2(i+1)^2/(4*a^2*b^2) + M2(i+1)*M2(i)/(2*a^3*b);
        end
        res.varSojournTime = V;
    end
    res.analyzer = 'exact:M/G/1-prio-pr';
end
end
