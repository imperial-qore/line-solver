function [W,rho,res]=qsys_mm1(lambda,mu,varargin)
% W=QSYS_MM1(LAMBDA,MU)
%
% [W, RHO] = QSYS_MM1(LAMBDA, MU) returns the mean response time W and the
% utilization RHO = LAMBDA/MU of the M/M/1 queue.
%
% [W, RHO, RES] = QSYS_MM1(LAMBDA, MU, 'tPoints', T, 'percentiles', P, 'nmax', N)
% also returns a struct with
%   meanQueueLength, varQueueLength, meanQueueLengthQ, varQueueLengthQ,
%   meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
%   probWait (rho), condMeanWaitingTime, throughput, utilization,
%   queueLengthDist ([P_0..P_N], default N until the tail is below 1e-14),
%   meanBusyPeriod, varBusyPeriod, meanIdlePeriod,
%   tPoints, waitingTimeCdf, sojournTimeCdf, busyPeriodPdf   (with 'tPoints')
%   percentiles, waitingTimePercentile, sojournTimePercentile (with 'percentiles')
% The busy-period density is f(t) = sqrt(MU/LAMBDA) exp(-(LAMBDA+MU) t) I_1(2 t sqrt(LAMBDA MU))/t.
%
% References: J. Sztrik, Basic Queueing Theory, 2021, Table 3; I. Adan and
% J. Resing, Queueing Systems, 2015, Secs. 4.2-4.6.
rho=lambda/mu;
W=rho/(1-rho) / lambda;
if rho >= 1 % saturated: no steady state, the mean response time is unbounded
    W = Inf;
end
if nargout > 2
    tPoints = []; pct = []; nmax = [];
    for i = 1:2:numel(varargin)
        switch lower(varargin{i})
            case 'tpoints', tPoints = varargin{i+1}(:)';
            case 'percentiles', pct = varargin{i+1}(:)';
            case 'nmax', nmax = varargin{i+1};
            otherwise
                line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
        end
    end
    if rho >= 1
        line_error('LINE:input:Unstable', mfilename, sprintf('unstable system: rho = %g >= 1', rho));
    end
    ET = 1/(mu*(1-rho));
    res = struct();
    res.meanQueueLength = rho/(1-rho);
    res.varQueueLength = rho/(1-rho)^2;
    res.meanQueueLengthQ = rho^2/(1-rho);
    res.varQueueLengthQ = rho^2*(1+rho-rho^2)/(1-rho)^2;
    res.meanWaitingTime = rho*ET;
    res.varWaitingTime = rho*(2-rho)/(mu^2*(1-rho)^2);
    res.meanSojournTime = ET;
    res.varSojournTime = ET^2;
    res.probWait = rho;
    res.condMeanWaitingTime = ET;
    res.throughput = lambda;
    res.utilization = rho;
    if isempty(nmax)
        nmax = max(1, ceil(log(1e-14)/log(rho)));
    end
    res.queueLengthDist = (1-rho)*rho.^(0:nmax);
    res.meanBusyPeriod = (1/mu)/(1-rho);
    res.varBusyPeriod = (1+rho)/(mu^2*(1-rho)^3);
    res.meanIdlePeriod = 1/lambda;
    if ~isempty(tPoints)
        t = max(tPoints, 0);
        res.tPoints = tPoints;
        res.waitingTimeCdf = (tPoints >= 0) .* (1 - rho*exp(-t/ET));
        res.sojournTimeCdf = (tPoints >= 0) .* (1 - exp(-t/ET));
        x = 2*t*sqrt(lambda*mu);
        f = sqrt(mu/lambda) ./ t .* besseli(1, x, 1) .* exp(x - (lambda+mu)*t);
        f(t == 0) = mu;   % lim_{t->0} f(t) = mu
        f(tPoints < 0) = 0;
        res.busyPeriodPdf = f;
    end
    if ~isempty(pct)
        res.percentiles = pct;
        res.sojournTimePercentile = ET*log(100./(100-pct));
        res.waitingTimePercentile = max(0, ET*log(100*rho./(100-pct)));
    end
    res.analyzer = 'exact:M/M/1';
end
end
