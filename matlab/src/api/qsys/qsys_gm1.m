function [W,res]=qsys_gm1(sigma,mu,varargin)
% W=QSYS_GM1(SIGMA,MU)

% sigma = Load at arrival instants (Laplace transform of the inter-arrival times)
%
% [W, RES] = QSYS_GM1(SIGMA, MU, 'lambda', LAMBDA, 'tPoints', T, 'percentiles', P)
% also returns the GI/M/1 measures, where SIGMA in (0,1) solves
% SIGMA = A*(MU (1-SIGMA)): meanWaitingTime, varWaitingTime, meanSojournTime,
% varSojournTime, probWait (SIGMA), condMeanWaitingTime, arrivalDist
% (Pi_n = (1-SIGMA) SIGMA^n, truncated where the tail is below 1e-14) and,
% with the arrival rate LAMBDA (rho = LAMBDA/MU), meanQueueLength,
% varQueueLength, meanQueueLengthQ, varQueueLengthQ, throughput,
% utilization and queueLengthDist (P_0 = 1-rho, P_n = rho (1-SIGMA) SIGMA^(n-1)).
%
% References: J. Sztrik, Basic Queueing Theory, 2021, Table 19; I. Adan and
% J. Resing, Queueing Systems, 2015, Ch. 8.
W=1/(1-sigma)/mu;
if nargout > 1
    lambda = []; tPoints = []; pct = [];
    for i = 1:2:numel(varargin)
        switch lower(varargin{i})
            case 'lambda', lambda = varargin{i+1};
            case 'tpoints', tPoints = varargin{i+1}(:)';
            case 'percentiles', pct = varargin{i+1}(:)';
            otherwise
                line_error(mfilename, sprintf('unknown option ''%s''', varargin{i}));
        end
    end
    if sigma <= 0 || sigma >= 1
        line_error(mfilename, 'sigma must lie in (0, 1)');
    end
    theta = mu*(1 - sigma);
    nmax = max(1, ceil(log(1e-14)/log(sigma)));
    res = struct();
    res.meanWaitingTime = sigma/theta;
    res.varWaitingTime = sigma*(2 - sigma)/theta^2;
    res.meanSojournTime = W;
    res.varSojournTime = 1/theta^2;
    res.probWait = sigma;
    res.condMeanWaitingTime = 1/theta;
    res.arrivalDist = (1 - sigma)*sigma.^(0:nmax);
    if ~isempty(lambda)
        rho = lambda/mu;
        res.meanQueueLength = rho/(1 - sigma);
        res.varQueueLength = rho*(1 + sigma - rho)/(1 - sigma)^2;
        res.meanQueueLengthQ = rho*sigma/(1 - sigma);
        res.varQueueLengthQ = rho*sigma*(1 + sigma - rho*sigma)/(1 - sigma)^2;
        res.throughput = lambda;
        res.utilization = rho;
        res.queueLengthDist = [1 - rho, rho*(1 - sigma)*sigma.^(0:nmax-1)];
    end
    if ~isempty(tPoints)
        t = max(tPoints, 0);
        res.tPoints = tPoints;
        res.waitingTimeCdf = (tPoints >= 0) .* (1 - sigma*exp(-theta*t));
        res.sojournTimeCdf = (tPoints >= 0) .* (1 - exp(-theta*t));
    end
    if ~isempty(pct)
        res.percentiles = pct;
        res.waitingTimePercentile = max(0, log(100*sigma./(100 - pct))/theta);
        res.sojournTimePercentile = log(100./(100 - pct))/theta;
    end
    res.analyzer = 'exact:GI/M/1';
end
end
