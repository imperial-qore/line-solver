function [blocProb, r, niter, lossProb] = qsys_mmcc_retrial_fp(lambda, mu, c, tol, maxiter, p, q)
% [blocProb, r, niter] = QSYS_MMCC_RETRIAL_FP(LAMBDA, MU, C, TOL, MAXITER)
% [blocProb, r, niter, lossProb] = QSYS_MMCC_RETRIAL_FP(LAMBDA, MU, C, TOL, MAXITER, P, Q)
%
% Fixed-point approximation for M/M/c/c retrial queues.
%
% Customers arrive at rate LAMBDA to a system with C servers, each with
% service rate MU. Blocked customers join an orbit and retry. Under the
% assumption that the retrial rate is small relative to the service rate,
% the total arrival flow (fresh + retrial) is approximated by a Poisson
% process with rate LAMBDA + r, where r satisfies the fixed-point equation:
%
%   r = (lambda + r) * B(lambda/mu + r/mu, c)
%
% and B(a, c) is the Erlang-B blocking probability for offered load a and
% c servers.
%
% With non-persistent customers (Phung-Duc 2019, Sec. 3.2), a blocked fresh
% customer joins the orbit with probability P and a blocked retrial customer
% returns to it with probability Q. The orbit then sends retrials at the rate
%
%   r = lambda * P * B / (1 - Q * B),   B = B((lambda + r)/mu, c),
%
% which is the equation above when P = Q = 1. A fresh customer is lost with
% probability LOSSPROB = B*(1-P) + B*P*(1-Q)*B/(1-Q*B), zero when P = Q = 1.
%
% INPUT:
%   lambda  : arrival rate
%   mu      : service rate per server
%   c       : number of servers (= capacity, no waiting room)
%   tol     : convergence tolerance (default: 1e-10)
%   maxiter : maximum iterations (default: 10000)
%   p       : probability that a blocked fresh customer joins the orbit (default: 1)
%   q       : probability that a blocked retrial customer stays in the orbit (default: 1)
%
% OUTPUT:
%   blocProb : blocking probability (fraction of arrivals lost or retried)
%   r        : additional arrival rate due to retrials
%   niter    : number of iterations to converge
%   lossProb : probability that a fresh customer is eventually lost
%
% REFERENCE:
%   Cohen (1957), fixed-point approximation for M/M/c/c retrial queues.
%   Phung-Duc, "Retrial Queueing Models: A Survey on Theory and
%   Applications", 2019, Eq. (1).

if nargin < 4 || isempty(tol)
    tol = 1e-10;
end
if nargin < 5 || isempty(maxiter)
    maxiter = 10000;
end
if nargin < 6 || isempty(p)
    p = 1;
end
if nargin < 7 || isempty(q)
    q = 1;
end
if p < 0 || p > 1 || q < 0 || q > 1
    line_error(mfilename, 'The join and persistence probabilities P and Q must be in [0, 1].');
end
if q >= 1 && p > 0 && lambda * p / mu >= c
    % a persistent orbit grows without bound: no fixed point exists
    line_error('LINE:input:Unstable', mfilename, sprintf( ...
        'unstable retrial queue: lambda*p/mu = %g >= c = %d, the persistent orbit grows without bound', lambda * p / mu, c));
end

r = 0;
niter = 0;
for iter = 1:maxiter
    niter = iter;
    a = (lambda + r) / mu;  % offered load
    b = ErlangB(a, c);
    % r = lambda*p*B + q*B*r, solved by the same iteration as Cohen's
    % r = (lambda + r)*B, to which it reduces when p = q = 1
    r_new = lambda * p * b + q * b * r;
    if abs(r_new - r) < tol
        r = r_new;
        break;
    end
    r = r_new;
end

blocProb = ErlangB((lambda + r) / mu, c);
lossProb = blocProb * (1 - p) + blocProb * p * (1 - q) * blocProb / (1 - q * blocProb);
end

function B = ErlangB(a, c)
% Erlang-B formula using the recursive method (numerically stable).
% B(a, c) = blocking probability for offered load a and c servers.
B = 1.0;
for i = 1:c
    B = a * B / (i + a * B);
end
end
