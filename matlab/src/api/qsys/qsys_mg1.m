function [W,rhohat,res]=qsys_mg1(lambda,mu,cs,varargin)
% W=QSYS_MG1(LAMBDA,MU,CS)
%
% [W, RHOHAT] = QSYS_MG1(LAMBDA, MU, CS) returns the Pollaczek-Khinchine mean
% response time of the M/G/1 queue with service rate MU and coefficient of
% variation CS, and RHOHAT = Q/(1+Q) with Q the mean number in system.
%
% [W, RHOHAT, RES] = QSYS_MG1(..., 'ES3', ES3) also returns a struct with
%   meanQueueLength, meanQueueLengthQ, meanWaitingTime, meanSojournTime,
%   probWait (rho), condMeanWaitingTime, throughput, utilization (rho), and,
%   when the third raw service moment ES3 is given, varWaitingTime,
%   varSojournTime, varQueueLength, varQueueLengthQ, analyzer.
%
% References: J. Sztrik, Basic Queueing Theory, 2021, Table 14; I. Adan and
% J. Resing, Queueing Systems, 2015, Secs. 7.6-7.8.

rho=lambda/mu;
Q = rho + rho^2/(2*(1-rho)) + lambda^2*cs^2/mu^2/(2*(1-rho));
W = Q/lambda;
rhohat = Q/(1+Q); % so that M/M/1 formulas still hold
if rho >= 1 % saturated: no steady state, the mean response time is unbounded
    W = Inf; rhohat = 1;
end
if nargout > 2
    ES3 = [];
    for i = 1:2:numel(varargin)
        switch lower(varargin{i})
            case 'es3', ES3 = varargin{i+1};
            otherwise
                line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
        end
    end
    if rho >= 1
        line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
    end
    ES = 1/mu;
    ES2 = (1 + cs^2)/mu^2;
    EW = lambda*ES2/(2*(1 - rho));
    res = struct();
    res.meanQueueLength = lambda*EW + rho;
    res.meanQueueLengthQ = lambda*EW;
    res.meanWaitingTime = EW;
    res.meanSojournTime = EW + ES;
    res.probWait = rho;
    res.condMeanWaitingTime = EW/rho;
    res.throughput = lambda;
    res.utilization = rho;
    if ~isempty(ES3)
        t3 = lambda*ES3/(3*(1 - rho));
        VW = t3 + lambda^2*ES2^2/(4*(1 - rho)^2);
        h = lambda^2*ES2/(2*(1 - rho));
        res.varWaitingTime = VW;
        res.varSojournTime = VW + ES2 - ES^2;
        res.varQueueLengthQ = lambda^2*t3 + h^2 + h;
        res.varQueueLength = lambda^2*t3 + h^2 + lambda^2*(3 - 2*rho)*ES2/(2*(1 - rho)) + rho*(1 - rho);
    end
    res.analyzer = 'exact:M/G/1';
end
end
