function [N, Norb, R, U, res] = qsys_mg11_retrial(lambda, mu, cs, nu, policy)
% [N, NORB, R, U, RES] = QSYS_MG11_RETRIAL(LAMBDA, MU, CS, NU, POLICY)
%
% Exact mean performance of the M/G/1/1 retrial queue: Poisson arrivals of
% rate LAMBDA, one server with a general service time of rate MU (mean 1/MU)
% and squared coefficient of variation CS^2, no waiting room, and blocked
% customers that join an orbit and retry after exponential delays.
%
% POLICY = RetrialPolicy.LINEAR (default, classical): each orbiting customer
% retries at rate NU, so the orbit retries at rate n*NU. Falin and Templeton
% (1997, Sec. 1.3):
%   E[Norb] = lambda^2*b2/(2*(1-rho)) + lambda*rho/(NU*(1-rho)),   rho < 1.
%
% POLICY = RetrialPolicy.CONSTANT: the orbit retries at rate NU whatever its
% size. A departure leaves the server idle and the next customer to take it
% is an orbiting one with probability a = NU/(lambda+NU), so the number in
% system at departures follows X' = X - 1{X>0}*Bernoulli(a) + A, with A the
% Poisson(lambda*S) arrivals during a service. Its first two moments give
%   E[N] = (rho*(1-rho) + lambda^2*b2/2) / (a - rho),   rho < a,
% and, since N moves by +-1 and arrivals are Poisson, the departure-epoch
% mean is the time-average mean. Stability rho < a is Fayolle's condition
% for c = 1 (see qsys_retrial_isstable).
%
% OUTPUT:
%   N    : mean number in system (orbit plus server)
%   Norb : mean number in orbit
%   R    : mean response time, N/LAMBDA (Little)
%   U    : server utilization, rho = LAMBDA/MU
%   res  : struct with the fields above plus probIdle, probBlock (an
%          arriving customer finds the server busy, rho by PASTA),
%          meanOrbitTime (Norb/LAMBDA), meanRetrials (expected number of
%          failed retrials per customer, LINEAR only), probEmpty (P(N=0),
%          CONSTANT only) and policy
%
% REFERENCES:
%   G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
%   T. Phung-Duc, Retrial queueing models: a survey on theory and
%   applications, arXiv:1906.09560, 2019, Sec. 3.1.

if nargin < 5 || isempty(policy)
    policy = RetrialPolicy.LINEAR;
end
if lambda <= 0 || mu <= 0 || cs < 0 || nu <= 0
    line_error(mfilename, 'Rates must be positive and the coefficient of variation non-negative.');
end
rho = lambda / mu;
b2 = (1 + cs^2) / mu^2;  % second moment of the service time
switch policy
    case RetrialPolicy.LINEAR
        if rho >= 1
            line_error('LINE:input:Unstable', mfilename, sprintf('unstable retrial queue: rho = %g >= 1', rho));
        end
        Norb = lambda^2 * b2 / (2 * (1 - rho)) + lambda * rho / (nu * (1 - rho));
    case RetrialPolicy.CONSTANT
        a = nu / (lambda + nu);
        if rho >= a
            line_error('LINE:input:Unstable', mfilename, sprintf( ...
                'unstable retrial queue: rho = %g >= nu/(lambda+nu) = %g', rho, a));
        end
        Norb = (rho * (1 - rho) + lambda^2 * b2 / 2) / (a - rho) - rho;
    otherwise
        line_error(mfilename, sprintf('Unknown retrial policy %d.', policy));
end
U = rho;
N = Norb + rho;
R = N / lambda;
if nargout > 4
    res = struct();
    res.meanQueueLength = N;
    res.meanOrbitLength = Norb;
    res.meanResponseTime = R;
    res.meanOrbitTime = Norb / lambda;
    res.utilization = U;
    res.probIdle = 1 - rho;
    res.probBlock = rho;
    % Blocked arrivals (rate lambda*rho) all enter eventually, so that is the
    % rate of successful retrials. Under LINEAR the orbit attempts at rate
    % nu*E[Norb], so the failed retrials per customer follow from the mean.
    % Under CONSTANT the attempt rate nu*P(orbit>0) needs P(busy, orbit=0),
    % which depends on the whole service law, so it is not reported.
    if policy == RetrialPolicy.LINEAR
        res.meanRetrials = max(nu * Norb - lambda * rho, 0) / lambda;
    else
        res.meanRetrials = NaN;
    end
    res.probEmpty = NaN;
    if policy == RetrialPolicy.CONSTANT
        res.probEmpty = 1 - rho * (lambda + nu) / nu; % P(N=0) = 1 - rho/a
    end
    res.throughput = lambda;
    res.policy = policy;
end
end

