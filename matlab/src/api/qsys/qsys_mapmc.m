function result = qsys_mapmc(D0, D1, mu, c, varargin)
% QSYS_MAPMC Analyzes a MAP/M/c queue using Q-MAM.
%
% RESULT = QSYS_MAPMC(D0, D1, MU, C) analyzes a MAP/M/c queue with:
%   D0 - MAP hidden transition matrix (n x n)
%   D1 - MAP arrival transition matrix (n x n)
%   MU - Exponential service rate
%   C  - Number of servers
%
% RESULT = QSYS_MAPMC(..., 'maxNumComp', N) sets max queue length probs (default 500)
%
% Returns a struct with fields:
%   meanQueueLength   - Mean number of customers in system
%   meanWaitingTime   - Mean waiting time in queue
%   meanSojournTime   - Mean sojourn time (waiting + service)
%   utilization       - Server utilization (per server)
%   queueLengthDist   - Queue length distribution P(Q=n)
%   waitingTimePH     - Struct with alpha and T for waiting time PH
%   analyzer          - Name of analyzer used
%
% See also Q_CT_MAP_M_C, qsys_mapph1, qsys_mapm1

% Parse optional arguments
p = inputParser;
addParameter(p, 'maxNumComp', 500);
parse(p, varargin{:});

maxNumComp = p.Results.maxNumComp;

% Call Q-MAM solver
[ql, wait_alpha, Smat, meanQ] = Q_CT_MAP_M_C(D0, D1, mu, c, 'MaxNumComp', maxNumComp);

% Compute arrival rate from MAP
theta = ctmc_solve(D0 + D1);
lambda = sum(theta * D1);

% Compute utilization
rho = lambda / (mu * c);

% Mean queue length and waiting time in closed form: ql is truncated at maxNumComp, and the
% waiting-time PH stops its fixed point at a 1e-10 step, both far off at high load
meanQL = meanQ.L;
meanWT = meanQ.Lq / lambda;

% Mean service time
meanService = 1.0 / mu;

% Mean sojourn time = waiting + service
meanST = meanWT + meanService;

% Build result struct
result = struct();
result.meanQueueLength = meanQL;
result.meanWaitingTime = meanWT;
result.meanSojournTime = meanST;
result.utilization = rho;
result.queueLengthDist = ql;
result.waitingTimePH = struct('alpha', wait_alpha, 'T', Smat);
result.analyzer = sprintf('Q-MAM:MAP/M/%d', c);

end
