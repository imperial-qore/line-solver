function res = qsys_mg1_busy(lambda, mu, cs, varargin)
% QSYS_MG1_BUSY Busy-period analysis of the M/G/1 queue.
%
% RES = QSYS_MG1_BUSY(LAMBDA, MU, CS) returns the moments of the busy period
% BP of an M/G/1 queue with Poisson arrivals (rate LAMBDA) and service rate
% MU, coefficient of variation CS, rho = LAMBDA/MU < 1 (Takacs):
%
%   E[BP]   = E[S]/(1-rho),   E[BP^2] = E[S^2]/(1-rho)^3,
%   E[BP^3] = E[S^3]/(1-rho)^4 + 3 LAMBDA E[S^2]^2/(1-rho)^5,
%
% the number of customers served in a busy period, with mean 1/(1-rho) and
% variance (rho(1-rho) + LAMBDA^2 E[S^2])/(1-rho)^3, and the idle period,
% exponential with mean 1/LAMBDA.
%
% Options:
%   'ES3', ES3        - third raw service moment, for E[BP^3]
%   'lst', LST        - service LST handle LST(s) = E[exp(-s S)]; with
%   'sPoints', S      - points s >= 0 where the busy-period LST
%                       BP*(s) = LST(s + LAMBDA - LAMBDA BP*(s)) is evaluated
%                       by fixed-point iteration (a contraction on [0,1])
%
% RES fields: meanBusyPeriod, varBusyPeriod, thirdMomentBusyPeriod (with
% 'ES3'), meanServed, varServed, meanIdlePeriod, busyFraction (rho),
% busyPeriodRate (LAMBDA (1-rho), busy periods per unit time),
% sPoints and busyPeriodLst (with 'lst' and 'sPoints'), analyzer.
%
% References:
%   L. Takacs, Introduction to the Theory of Queues, Oxford Univ. Press, 1962.
%   I. Adan and J. Resing, Queueing Systems, TU Eindhoven, 2015, Sec. 7.9.
%
% See also QSYS_MG1, QSYS_MM1
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isscalar(lambda) || lambda <= 0 || ~isscalar(mu) || mu <= 0 || ~isscalar(cs) || cs < 0
    line_error('LINE:input:Argument', mfilename, 'lambda and mu must be positive scalars and cs non-negative');
end
ES3 = []; lst = []; sPoints = [];
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'es3', ES3 = varargin{i+1};
        case 'lst', lst = varargin{i+1};
        case 'spoints', sPoints = varargin{i+1}(:)';
        otherwise
            line_error('LINE:input:Argument', mfilename, sprintf('unknown option ''%s''', varargin{i}));
    end
end
rho = lambda / mu;
if rho >= 1
    line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
end
ES = 1/mu;
ES2 = (1 + cs^2)/mu^2;
EBP = ES / (1 - rho);
EBP2 = ES2 / (1 - rho)^3;
res = struct();
res.meanBusyPeriod = EBP;
res.varBusyPeriod = EBP2 - EBP^2;
if ~isempty(ES3)
    res.thirdMomentBusyPeriod = ES3/(1 - rho)^4 + 3*lambda*ES2^2/(1 - rho)^5;
end
res.meanServed = 1 / (1 - rho);
res.varServed = (rho*(1 - rho) + lambda^2*ES2) / (1 - rho)^3;
res.meanIdlePeriod = 1 / lambda;
res.busyFraction = rho;
res.busyPeriodRate = lambda * (1 - rho);
if ~isempty(sPoints)
    if isempty(lst)
        line_error('LINE:input:Argument', mfilename, 'sPoints needs the service LST (option ''lst'')');
    end
    if any(sPoints < 0)
        line_error('LINE:input:Argument', mfilename, 'sPoints must be non-negative');
    end
    v = zeros(size(sPoints));
    for k = 1:numel(sPoints)
        s = sPoints(k);
        b = 0;
        for it = 1:100000
            bn = real(lst(s + lambda - lambda*b));
            if abs(bn - b) <= 1e-14
                b = bn;
                break
            end
            b = bn;
        end
        v(k) = b;
    end
    res.sPoints = sPoints;
    res.busyPeriodLst = v;
end
res.analyzer = 'exact:M/G/1-busy';
end
