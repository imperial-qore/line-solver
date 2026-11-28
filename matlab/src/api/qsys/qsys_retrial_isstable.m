function [isStable, margin, reason] = qsys_retrial_isstable(lambda, mu, c, alpha, policy, p, q, gamma, maxOrbit)
% [ISSTABLE, MARGIN, REASON] = QSYS_RETRIAL_ISSTABLE(LAMBDA, MU, C, ALPHA, POLICY, P, Q, GAMMA, MAXORBIT)
%
% Stability (positive recurrence) of the M/M/c/c retrial queue with Poisson
% arrivals of rate LAMBDA, C exponential servers of rate MU and exponential
% retrials. LAMBDA and MU may be vectors, one entry per class.
%
% INPUT:
%   lambda   : arrival rate(s)
%   mu       : service rate(s) per server
%   c        : number of servers (no waiting room)
%   alpha    : retrial rate(s); per orbiting customer under LINEAR, of the
%              whole orbit under CONSTANT
%   policy   : RetrialPolicy.LINEAR (default) or RetrialPolicy.CONSTANT
%   p        : prob. that a blocked fresh customer joins the orbit (default 1)
%   q        : prob. that a blocked retrial customer stays in the orbit (default 1)
%   gamma    : orbit abandonment rate per orbiting customer (default 0)
%   maxOrbit : orbit capacity, -1 or Inf for unbounded (default -1)
%
% OUTPUT:
%   isStable : true when the orbit size is positive recurrent
%   margin   : slack of the condition (positive iff stable; Inf when the
%              orbit cannot grow without bound)
%   reason   : the condition applied, as text
%
% CONDITIONS:
%   A finite orbit, gamma > 0, or q < 1 under LINEAR always gives a stable
%   chain: the orbit then loses customers at a rate that grows with its size.
%   LINEAR with q = 1 and gamma = 0: the servers saturate as the orbit grows,
%   so the queue is stable iff sum_k lambda_k*p_k/mu_k < c (Falin and
%   Templeton 1997, Sec. 2.1 for p = 1).
%   CONSTANT, single class, gamma = 0: with a large orbit the busy servers
%   form an Erlang loss system of offered load (lambda+alpha)/mu, so with
%   x = B((lambda+alpha)/mu, c) the orbit drift is negative iff
%     lambda*p*x < alpha*(1-x) + alpha*(1-q)*x,
%   which for c = 1, p = q = 1 is Fayolle's lambda/mu < alpha/(lambda+alpha)
%   (Artalejo, Gomez-Corral and Neuts 2001 for p = q = 1).
%
% A multiclass queue under CONSTANT retrial, or with some classes self-
% limiting and others not, has no known necessary-and-sufficient condition
% and is refused.
%
% REFERENCES:
%   G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
%   J. R. Artalejo, A. Gomez-Corral and M. F. Neuts, Analysis of multiserver
%   queues with constant retrial rate, EJOR 135 (2001) 569-581.
%   T. Phung-Duc, Retrial queueing models: a survey on theory and
%   applications, arXiv:1906.09560, 2019.

K = numel(lambda);
if nargin < 5 || isempty(policy)
    policy = RetrialPolicy.LINEAR;
end
if nargin < 6 || isempty(p)
    p = ones(1, K);
end
if nargin < 7 || isempty(q)
    q = ones(1, K);
end
if nargin < 8 || isempty(gamma)
    gamma = zeros(1, K);
end
if nargin < 9 || isempty(maxOrbit)
    maxOrbit = -1;
end
lambda = lambda(:)'; mu = mu(:)';
p = expand(p, K, 'p'); q = expand(q, K, 'q'); gamma = expand(gamma, K, 'gamma');
mu = expand(mu, K, 'mu');
if isempty(alpha)
    alpha = zeros(1, K);
end
alpha = expand(alpha(:)', K, 'alpha');
if any(lambda < 0) || any(mu <= 0) || c < 1 || any(p < 0 | p > 1) || any(q < 0 | q > 1) || any(gamma < 0)
    line_error(mfilename, 'Invalid input: rates must be positive, c >= 1, and p, q in [0, 1].');
end

if isfinite(maxOrbit) && maxOrbit >= 0
    isStable = true; margin = Inf;
    reason = 'finite orbit: the chain is finite';
    return
end
selfLimiting = gamma > 0 | (policy == RetrialPolicy.LINEAR & q < 1) | p == 0 | lambda == 0;
if all(selfLimiting)
    isStable = true; margin = Inf;
    reason = 'every orbit loses customers at a rate growing with its size';
    return
end
switch policy
    case RetrialPolicy.LINEAR
        if any(selfLimiting)
            line_error('LINE:unsupported:Retrial', mfilename, ['No known stability condition for a multiclass retrial queue ' ...
                'that mixes persistent classes with self-limiting ones (q < 1 or orbit impatience).']);
        end
        if any(alpha <= 0)
            isStable = false; margin = -Inf;
            reason = 'LINEAR retrial with zero retrial rate: the orbit never empties';
            return
        end
        margin = c - sum(lambda .* p ./ mu);
        isStable = margin > 0;
        reason = 'LINEAR retrial, persistent orbit: sum(lambda.*p./mu) < c';
    case RetrialPolicy.CONSTANT
        if K > 1
            line_error('LINE:unsupported:Retrial', mfilename, ...
                'No known necessary-and-sufficient stability condition for a multiclass retrial queue under the CONSTANT policy.');
        end
        if alpha <= 0
            isStable = false; margin = -Inf;
            reason = 'CONSTANT retrial with zero retrial rate: the orbit never empties';
            return
        end
        x = erlangB((lambda + alpha) / mu, c);
        margin = alpha * (1 - x) + alpha * (1 - q) * x - lambda * p * x;
        isStable = margin > 0;
        reason = 'CONSTANT retrial: lambda*p*x < alpha*(1-x) + alpha*(1-q)*x, x = ErlangB((lambda+alpha)/mu, c)';
    otherwise
        line_error(mfilename, sprintf('Unknown retrial policy %d.', policy));
end
end

function v = expand(v, K, name)
if isscalar(v)
    v = v * ones(1, K);
elseif numel(v) ~= K
    line_error(mfilename, sprintf('%s must be a scalar or have one entry per class (%d).', name, K));
else
    v = v(:)';
end
end

function B = erlangB(a, c)
B = 1.0;
for i = 1:c
    B = a * B / (i + a * B);
end
end
