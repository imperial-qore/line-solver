function [V, res] = qsys_mg1_conservation(lambda, mu, cs, W)
% QSYS_MG1_CONSERVATION Kleinrock conservation law of the multiclass M/G/1 queue.
%
% V = QSYS_MG1_CONSERVATION(LAMBDA, MU, CS) returns the invariant
%
%   V = sum_i rho_i E[W_i] = rho LAMBDA E[S^2] / (2 (1 - rho)),
%
% which holds for every work-conserving non-preemptive discipline that does
% not use the service times (and for shortest processing time first), with
% rho_i = LAMBDA_i/MU_i, rho = sum rho_i, LAMBDA E[S^2] = sum_i LAMBDA_i (1+CS_i^2)/MU_i^2.
%
% [V, RES] = QSYS_MG1_CONSERVATION(LAMBDA, MU, CS, W) also checks the
% per-class mean waiting times W of a candidate discipline: RES.residual is
% sum_i rho_i W_i - V. RES.fcfsWaitingTime is the common FCFS mean wait
% V/rho. A missing W gives RES.residual = NaN.
%
% Reference: I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015,
% Sec. 9.4; L. Kleinrock, Queueing Systems, Vol. II, Wiley, 1976, Sec. 3.4.
%
% See also QSYS_MG1_PRIO, QSYS_MG1_SJF
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = reshape(lambda, [], 1);
mu = reshape(mu, [], 1);
cs = reshape(cs, [], 1);
if ~isequal(length(lambda), length(mu), length(cs)) || any(lambda <= 0) || any(mu <= 0) || any(cs < 0)
    line_error('LINE:input:Argument', mfilename, 'lambda, mu, cs must be equal-length, lambda and mu positive, cs non-negative');
end
rho_i = lambda ./ mu;
rho = sum(rho_i);
if rho >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
end
lES2 = sum(lambda .* (1 + cs.^2) ./ mu.^2);
V = rho * lES2 / (2 * (1 - rho));
res = struct('invariant', V, 'fcfsWaitingTime', V / rho, 'residual', NaN);
if nargin > 3 && ~isempty(W)
    W = reshape(W, [], 1);
    if length(W) ~= length(lambda)
        line_error('LINE:input:Argument', mfilename, 'W must have one entry per class');
    end
    res.residual = sum(rho_i .* W) - V;
end
end
