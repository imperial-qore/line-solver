function result = qsys_mapmap1(C0, C1, D0, D1, varargin)
% QSYS_MAPMAP1 Analyzes a MAP/MAP/1 queue using BUTools MAPMAP1.
%
% RESULT = QSYS_MAPMAP1(C0, C1, D0, D1) analyzes a MAP/MAP/1 queue with:
%   C0    - Arrival MAP hidden transition matrix (n x n)
%   C1    - Arrival MAP arrival transition matrix (n x n)
%   D0    - Service MAP hidden transition matrix (m x m)
%   D1    - Service MAP observable transition matrix (m x m)
%
% MAPMAP1 solves the QBD over (number in system, arrival phase, service
% phase), so the serial correlation of the service MAP is honoured. Until
% 2026-11 the service MAP was collapsed to its stationary marginal PH and the
% queue solved as MAP/PH/1 by MMAPPH1FCFS, which dropped that correlation.
%
% RESULT = QSYS_MAPMAP1(..., 'numQLMoms', K) computes K queue length moments
% RESULT = QSYS_MAPMAP1(..., 'numQLProbs', N) computes N queue length probs
% RESULT = QSYS_MAPMAP1(..., 'numSTMoms', K) computes K sojourn time moments
%
% Returns a struct with fields:
%   meanQueueLength   - Mean number of customers in system
%   meanWaitingTime   - Mean waiting time in queue
%   meanSojournTime   - Mean sojourn time (waiting + service)
%   utilization       - Server utilization
%   queueLengthDist   - Queue length distribution P(Q=n)
%   queueLengthMoments- Raw moments of queue length
%   sojournTimeMoments- Raw moments of sojourn time
%   analyzer          - Name of analyzer used
%
% See also MAPMAP1, qsys_mapph1, qsys_phph1

% Parse optional arguments
p = inputParser;
addParameter(p, 'numQLMoms', 3);
addParameter(p, 'numQLProbs', 100);
addParameter(p, 'numSTMoms', 3);
parse(p, varargin{:});

numQLMoms = p.Results.numQLMoms;
numQLProbs = p.Results.numQLProbs;
numSTMoms = p.Results.numSTMoms;

% Call BUTools solver on the MAP/MAP/1 queue
[ncMoms, ncDistr, stMoms] = MAPMAP1(C0, C1, D0, D1, ...
    'ncMoms', numQLMoms, 'ncDistr', numQLProbs, 'stMoms', numSTMoms);

% Compute utilization from arrival and service rates
thetaArr = ctmc_solve(C0 + C1);
lambda = sum(thetaArr * C1);

thetaSvc = ctmc_solve(D0 + D1);
mu = sum(thetaSvc * D1);
rho = lambda / mu;

% Extract results
if ~isempty(ncMoms)
    meanQL = ncMoms(1);
else
    meanQL = 0;
end

if ~isempty(stMoms)
    meanST = stMoms(1);
else
    meanST = 0;
end

% Mean service time of the service MAP
meanService = 1 / mu;

% Waiting time = sojourn time - service time
meanWT = max(0, meanST - meanService);

% Build result struct
result = struct();
result.meanQueueLength = meanQL;
result.meanWaitingTime = meanWT;
result.meanSojournTime = meanST;
result.utilization = rho;
result.queueLengthDist = ncDistr;
result.queueLengthMoments = ncMoms;
result.sojournTimeMoments = stMoms;
result.analyzer = 'BUTools:MAPMAP1';

end
