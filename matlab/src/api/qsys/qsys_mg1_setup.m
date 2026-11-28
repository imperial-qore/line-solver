function [W, Wq, U, Q, res] = qsys_mg1_setup(lambda, mu, cs, EU, varargin)
% QSYS_MG1_SETUP Exact mean analysis of the M/G/1 queue with setup times.
%
% [W, WQ, U, Q] = QSYS_MG1_SETUP(LAMBDA, MU, CS, EU, EU2)
% [W, WQ, U, Q] = QSYS_MG1_SETUP(LAMBDA, MU, CS, UDIST)
% [W, WQ, U, Q, RES] = QSYS_MG1_SETUP(...)
%
% FCFS single server with Poisson arrivals (rate LAMBDA) and general service
% (rate MU, coefficient of variation CS). The server switches off when the
% system empties; the customer arriving to an empty system starts a setup
% time U, after which service resumes. With rho = LAMBDA/MU < 1 and
% E[R] = E[S^2]/(2E[S]),
%
%   Wq = rho E[R]/(1-rho) + (2 E[U] + LAMBDA E[U^2]) / (2 (1 + LAMBDA E[U])).
%
% Inputs:
%   EU, EU2 - first two raw moments of the setup time (EU >= 0)
%   UDIST   - setup Distribution, in place of EU and EU2
%
% Outputs:
%   W   - mean response time, Wq + 1/MU
%   Wq  - mean waiting time, setup included
%   U   - fraction of time the server is serving, rho
%   Q   - mean number in system, LAMBDA*W
%   RES - struct with probIdle (server off and idle), probSetup (in setup),
%         meanQueueLengthQ, meanSojournTime, meanWaitingTime, analyzer
%
% Reference: I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015,
% Sec. 10.1.
%
% See also QSYS_MG1, QSYS_MG1_EXCEPTIONAL, QSYS_MG1_VACATION
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isa(EU, 'Distribution')
    Udist = EU;
    EU = Udist.getMean();
    EU2 = Udist.getVar() + EU^2;
else
    if isempty(varargin) || ~isnumeric(varargin{1})
        line_error('LINE:input:Argument', mfilename, 'qsys_mg1_setup needs the second moment EU2 of the setup time after EU, or a setup Distribution in place of EU');
    end
    EU2 = varargin{1};
end
if ~isscalar(lambda) || lambda <= 0 || ~isscalar(mu) || mu <= 0 || ~isscalar(cs) || cs < 0
    line_error('LINE:input:Argument', mfilename, 'lambda and mu must be positive scalars and cs non-negative');
end
if EU < 0 || EU2 < EU^2 - 1e-12 * max(1, EU^2)
    line_error('LINE:input:Argument', mfilename, 'setup moments must satisfy EU >= 0 and EU2 >= EU^2');
end
rho = lambda / mu;
if rho >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
end
ES2 = (1 + cs^2) / mu^2;
Wq = lambda * ES2 / (2 * (1 - rho)) + (2*EU + lambda*EU2) / (2 * (1 + lambda*EU));
W = Wq + 1/mu;
U = rho;
Q = lambda * W;
if nargout > 4
    res = struct();
    res.meanWaitingTime = Wq;
    res.meanSojournTime = W;
    res.meanQueueLength = Q;
    res.meanQueueLengthQ = lambda * Wq;
    res.utilization = rho;
    res.probIdle = (1 - rho) / (1 + lambda*EU);
    res.probSetup = (1 - rho) * lambda * EU / (1 + lambda*EU);
    res.analyzer = 'exact:M/G/1-setup';
end
end
