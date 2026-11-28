function [W, Wq, U, Q] = qsys_mg1_breakdown(lambda, mu, cs, alpha, ER, varargin)
% QSYS_MG1_BREAKDOWN - M/G/1 FCFS queue whose server breaks down and is repaired
%
% [W, Wq, U, Q] = QSYS_MG1_BREAKDOWN(LAMBDA, MU, CS, ALPHA, ER, ER2, RLST)
% [W, Wq, U, Q] = QSYS_MG1_BREAKDOWN(LAMBDA, MU, CS, ALPHA, RDIST)
% [W, Wq, U, Q] = QSYS_MG1_BREAKDOWN(LAMBDA, MU, CS, FDIST, ...)
%
% Exact mean-value solution of the M/G/1 FCFS queue with the server semantics
% of Queue.setBreakdown with no down service:
%   - the server alternates between UP and DOWN; an up server fails after an
%     exponential time of rate ALPHA WHETHER BUSY OR IDLE, and a down server is
%     restored after a general repair time R;
%   - arrivals keep joining the queue while the server is down;
%   - a job interrupted by a failure resumes its remaining service when the
%     server is repaired (preemptive resume), and no job is served while down.
%
% Because the failure clock runs while idle, a job arriving to an empty system
% may find the server down. The busy period then opens with the residual
% repair time D, whose first two moments need the repair LST at LAMBDA:
%   p = ALPHA/(LAMBDA+ALPHA),  r = R*(LAMBDA) = E[exp(-LAMBDA R)]
%   E[D]   = p (E[R] - (1-r)/LAMBDA) / (1 - p r)
%   E[D^2] = p (E[R^2] - 2E[R]/LAMBDA + 2(1-r)/LAMBDA^2) / (1 - p r)
% Every job, once at the head of the queue with the server up, occupies the
% server for its completion time C = S + (repairs during S) (Gaver 1962):
%   E[C]   = E[S] (1 + ALPHA E[R])
%   E[C^2] = E[S^2] (1 + ALPHA E[R])^2 + ALPHA E[S] E[R^2]
% and the queue is an M/G/1 with exceptional first service C0 = D + C (Welch
% 1964; Avi-Itzhak and Naor 1963), whose departure-epoch generating function
% gives, with a = LAMBDA E[C], a0 = LAMBDA E[C0], a2 = LAMBDA^2 E[C^2],
% a02 = LAMBDA^2 E[C0^2],
%   E[N] = ((2 a0 + a02)(1 - a) + a0 a2) / (2 (1 - a) (1 - a + a0)).
% The queue is stable iff LAMBDA E[S] (1 + ALPHA E[R]) < 1.
%
% Inputs:
%   LAMBDA - Poisson arrival rate
%   MU     - service rate, E[S] = 1/MU
%   CS     - coefficient of variation of the service time, E[S^2] = (1+CS^2)/MU^2
%   ALPHA  - failure rate of an up server (ALPHA = 0: no failures, the M/G/1);
%            or FDIST, an Exp failure-time Distribution
%   ER,ER2 - first two raw moments of the repair time
%   RLST   - repair LST at the arrival rate, R*(LAMBDA), a number in (0,1) or
%            a function handle of s
%   RDIST  - repair Distribution, in place of ER, ER2 and RLST
%
% Outputs:
%   W  - mean response time (sojourn) of a job
%   Wq - W - 1/MU: the mean time a job spends in the system not being served,
%        queueing and service interruptions included
%   U  - utilization LAMBDA/MU, the fraction of time the server is doing work
%        (the work-weighted utilization SolverCTMC reports at a breakdown station)
%   Q  - mean number of jobs in the system, LAMBDA*W
%
% References:
%   D. P. Gaver, A waiting line with interrupted service, including priorities,
%   J. Royal Statistical Society B 24(1), 1962.
%   B. Avi-Itzhak and P. Naor, Some queuing problems with the service station
%   subject to breakdown, Operations Research 11(3), 1963.
%   P. D. Welch, On a generalized M/G/1 queuing process in which the first
%   customer of each busy period receives exceptional service, Operations
%   Research 12(5), 1964.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isa(alpha, 'Distribution')
    if ~isa(alpha, 'Exp')
        line_error('LINE:unsupported:NonExponential', mfilename, ['the closed form needs an exponential failure time: ' ...
            'a non-exponential up time makes the server status at an idle arrival depend on its age']);
    end
    alpha = alpha.getRate();
end
if isa(ER, 'Distribution')
    Rdist = ER;
    if ~isempty(varargin)
        line_error('LINE:input:Argument', mfilename, 'a repair Distribution replaces ER, ER2 and RLST; give no further arguments');
    end
    ER = Rdist.getMean();
    ER2 = Rdist.getVar() + ER^2;
    rlst = Rdist.evalLST(lambda);
else
    if numel(varargin) ~= 2
        line_error('LINE:input:Argument', mfilename, ['qsys_mg1_breakdown needs ER, ER2 and RLST = R*(lambda), the repair LST at ' ...
            'the arrival rate (failures also strike an idle server), or a repair Distribution in place of ER']);
    end
    ER2 = varargin{1};
    rlst = varargin{2};
    if isa(rlst, 'function_handle')
        rlst = rlst(lambda);
    end
end

if ~(lambda > 0) || ~(mu > 0) || ~isfinite(mu) || ~(cs >= 0)
    line_error('LINE:input:Argument', mfilename, 'qsys_mg1_breakdown needs lambda > 0, 0 < mu < Inf and cs >= 0');
end
if ~(alpha >= 0) || ~isfinite(alpha)
    line_error('LINE:input:Argument', mfilename, 'qsys_mg1_breakdown needs a finite failure rate alpha >= 0');
end
if ~(ER > 0) || ~isfinite(ER) || ~(ER2 >= ER^2 * (1 - 1e-12)) || ~isfinite(ER2)
    line_error('LINE:input:Argument', mfilename, 'qsys_mg1_breakdown needs a repair time with 0 < E[R] < Inf and E[R]^2 <= E[R^2] < Inf');
end
if ~(rlst > 0 && rlst < 1)
    line_error('LINE:input:Argument', mfilename, 'the repair LST at lambda, R*(lambda), must lie in (0,1)');
end

ES = 1 / mu;
ES2 = (1 + cs^2) / mu^2;
avail = 1 + alpha * ER;              % E[C]/E[S]
EC = ES * avail;
EC2 = ES2 * avail^2 + alpha * ES * ER2;
a = lambda * EC;
if a >= 1
    line_error('LINE:numerical:Instability', mfilename, sprintf(['System is unstable: lambda E[S] (1 + alpha E[R]) = %.6f >= 1'], a));
end

% residual repair time D met by a job arriving to an empty system
p = alpha / (lambda + alpha);
ED = p * (ER - (1 - rlst) / lambda) / (1 - p * rlst);
ED2 = p * (ER2 - 2 * ER / lambda + 2 * (1 - rlst) / lambda^2) / (1 - p * rlst);
EC0 = ED + EC;
EC02 = ED2 + 2 * ED * EC + EC2;

a0 = lambda * EC0;
a2 = lambda^2 * EC2;
a02 = lambda^2 * EC02;
Q = ((2 * a0 + a02) * (1 - a) + a0 * a2) / (2 * (1 - a) * (1 - a + a0));
W = Q / lambda;
Wq = W - ES;
U = lambda * ES;
end
