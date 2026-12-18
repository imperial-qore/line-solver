function [Q, Usir, P0, stable, tau, method] = pfqn_oi_open(lambda, mu, options, admissible)
% [Q, USIR, P0, STABLE, TAU, METHOD] = PFQN_OI_OPEN(LAMBDA, MU, OPTIONS, ADMISSIBLE)
%
% Exact steady-state means of an OPEN order-independent (OI) station fed by
% Poisson traffic. An OI queue is quasi-reversible (Berezner, Kriel and
% Krzesinski 1995, Thm 1), so in an open network of OI and BCMP stations each
% OI station has the isolated product-form marginal
%
%   pi(n) = P0 * Phi(n) * prod_r lambda_r^{n_r},
%   Phi(0) = 1,  Phi(n) = (1/mu(n)) sum_{r: n_r>0} Phi(n - e_r),
%
% with lambda_r the class-r traffic offered to the station (arrival rate times
% visit ratio, unit mean job size in the units of mu). The only difficulty
% beyond the closed case is that P0 = 1/sum_n Phi(n) lambda^n is an INFINITE
% sum. It is evaluated exactly, without truncation, whenever the rate
% saturates.
%
% SATURATION RECURSION. Let tau be the per-class cutoffs with
% mu(n) = mu(min(n, tau)) (PAS_SATURATION_CUTOFFS / SATURATION_CUTOFFS). The
% count lattice splits into the macrostates m in prod_r {0..tau_r}, where
% m_r = tau_r stands for every n_r >= tau_r. Summing the balance recursion over
% a macrostate, with G(m) = sum_{n in m} Phi(n) lambda^n, gives
%
%   G(m) (mu(m) - sum_{r in sat(m)} lambda_r) = sum_{r: m_r>0} lambda_r G(m - e_r),
%
% sat(m) = {r : m_r = tau_r > 0}, G(0) = 1. The same summation applied to
% n_j Phi(n) lambda^n and to the in-service weight Xi_j(n) of PFQN_OI_INSVC
% gives, with den(m) = mu(m) - sum_{r in sat(m)} lambda_r,
%
%   H_j(m) den(m) = sum_{r: m_r>0} lambda_r H_j(m - e_r)
%                   + lambda_j 1{m_j>0} (1{m_j = tau_j} G(m) + G(m - e_j)),
%   S_j(m) den(m) = sum_{r: m_r>0} lambda_r S_j(m - e_r)
%                   + lambda_j 1{m_j>0} 1{mu(m) > mu(m - e_j)} G(m - e_j),
%
% and E[n_j] = sum_m H_j(m) / sum_m G(m), E[sir_j] = sum_m S_j(m) / sum_m G(m).
% A reachable macrostate with den(m) <= 0 makes the series over its saturated
% coordinates diverge: the station is unstable. With tau = 1 (a rate that
% depends only on which classes are present, e.g. SN_COMPAT_RATE pools) the
% recursion is the class-subset form of the Bonald-Comte-Mathieu (2017)
% recursion, G(A)(mu(A) - lambda(A)) = sum_{i in A} lambda_i G(A \ {i}).
% Cost O(R prod_r (tau_r+1)) rate evaluations and O(R^2 prod_r (tau_r+1)) flops.
%
% NON-SATURATING RATES. When mu does not saturate within OPTIONS.taumax per
% class (an infinite-server-like rate, for instance), the rate is frozen at a
% uniform cutoff T, mu_T(n) = mu(min(n, T)), the recursion above is applied to
% mu_T, and T is doubled until the queue lengths move by less than OPTIONS.tol
% (relative). METHOD is then 'oi.trunc' and the answer carries that tolerance;
% the run fails by name when the macrostate box would exceed OPTIONS.maxstates.
%
% Parameters:
%   lambda  - (1 x R) class traffic offered to the station (>= 0).
%   mu      - function handle mu(n) on the per-class count vector n (1 x R),
%             permutation-invariant total service rate; mu(0) is not called.
%   options - struct, optional fields (a solver options struct may be passed
%             as is: its tol is the 'oi.trunc' tolerance):
%               tol       relative tolerance of the 'oi.trunc' branch (1e-8)
%               taumax    per-class cutoff search limit (64)
%               maxstates macrostate budget of the 'oi.trunc' branch (2e6)
%   admissible - optional function handle ADMISSIBLE(n) on the per-class count
%             vector (1 x R). When given, the station holds only the states
%             with ADMISSIBLE(n) true and an arrival that would leave the set
%             is lost (an OI loss queue). The set must contain 0 and be closed
%             under removing a job; the law is the unrestricted one renormalized
%             over it, so Q, Usir and P0 are those of the loss queue. Example:
%             the FCFM non-bipartite matching model (Comte 2022) is
%             mu(n) = lambda(N(supp n)) with ADMISSIBLE(n) true when supp n is
%             an independent set of the compatibility graph. See PFQN_OI_MIXED.
%
% Returns:
%   Q      - (1 x R) mean number of class-r jobs E[n_r] (Inf when unstable).
%   Usir   - (1 x R) mean number of class-r jobs in service E[sir_r]
%            (PFQN_OI_INSVC convention), Inf when unstable.
%   P0     - probability that the station is empty (0 when unstable).
%   stable - logical, false when some reachable macrostate has den(m) <= 0.
%   tau    - (1 x R) cutoffs used (frozen T for 'oi.trunc').
%   method - 'oi' (exact) or 'oi.trunc'.
%
% References:
%   Berezner, Kriel, Krzesinski (1995). Quasi-reversible multiclass queues with
%   order independent departure rates. Queueing Systems 19:345-359.
%   Bonald, Comte, Mathieu (2017). Performance of balanced fairness in resource
%   pools: a recursive approach. POMACS 1(2), Art. 41.
%   Berezner, Krzesinski (1996). Order independent loss queues. Queueing
%   Systems 23:331-335.
%   Comte (2022). Stochastic non-bipartite matching models and order-independent
%   loss queues. Stochastic Models 38(1):1-36.
%
% See also PFQN_NCOI, PFQN_OI_INSVC, SATURATION_CUTOFFS.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3 || isempty(options)
    options = struct();
end
if nargin < 4
    admissible = [];
end
lambda = lambda(:)';
R = numel(lambda);
% the open station is the mixed table with no closed class: a one-point lattice
[W, H, S, stable, tau, method] = pfqn_oi_mixed(lambda, Inf(1, R), mu, options, admissible);
if ~stable
    Q = Inf(1, R);
    Q(lambda <= 0) = 0;
    Usir = Q;
    P0 = 0;
    return
end
P0 = 1 / W(1);
Q = H(1, :) / W(1);
Usir = S(1, :) / W(1);
end
