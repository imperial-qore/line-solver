function [Q, Usir, B, Xadm, P0] = qsys_oi_loss(lambda, mu, K, Kr)
% [Q, USIR, B, XADM, P0] = QSYS_OI_LOSS(LAMBDA, MU, K, KR)
%
% Exact steady state of an order-independent (OI) LOSS queue: Poisson arrivals
% of R classes at rates LAMBDA, a permutation-invariant total service rate
% MU(n) of the per-class count vector, at most K jobs in total and at most
% KR(r) of class r; an arrival that would breach a limit is lost.
%
% Truncating an OI queue destroys quasi-reversibility but not the product form
% of the truncated chain: the stationary law is the unrestricted OI law
% renormalized over the admissible set A = {n : sum(n) <= K, n <= KR}
% (Berezner, Kriel, Krzesinski 1995, Sec. 6, total limit; Berezner and
% Krzesinski 1996, per-type limits). The renormalization holds on any set
% closed under removing the last arrival, which the partial balance
% mu(n) k(c) pi(c) = lambda_{c_n} pi(c_1..c_{n-1}) needs, and the box above is
% such a set. With g(n) = Phi(n) prod_r lambda_r^{n_r},
%
%   g(0) = 1,  g(n) = (1/mu(n)) sum_{r: n_r>0} lambda_r g(n - e_r),  n in A,
%
% and by PASTA the class-r blocking probability is the mass of the states in
% which a class-r arrival is refused, B_r = P(sum(n) = K or n_r = KR(r)). The
% in-service means use the weight Xi_r of PFQN_OI_INSVC on the same set. The
% queue is exact only IN ISOLATION: a loss OI queue is not quasi-reversible, so
% it does not compose into a product-form network.
%
% Parameters:
%   lambda - (1 x R) arrival rates (>= 0).
%   mu     - function handle mu(n) on the per-class count vector (1 x R).
%   K      - total limit (Inf for none).
%   Kr     - (1 x R) per-class limits (Inf for none); optional.
%   At least one limit must make A finite for every class with lambda_r > 0.
%
% Returns:
%   Q    - (1 x R) mean number of class-r jobs.
%   Usir - (1 x R) mean number of class-r jobs in service.
%   B    - (1 x R) blocking (loss) probability seen by a class-r arrival.
%   Xadm - (1 x R) admitted throughput lambda_r (1 - B_r).
%   P0   - probability of the empty station.
%
% References:
%   Berezner, Kriel, Krzesinski (1995). Queueing Systems 19:345-359, Sec. 6.
%   Berezner, Krzesinski (1996). Order independent loss queues. Queueing
%   Systems 23:331-335.
%
% See also PFQN_OI_OPEN, PFQN_OI_INSVC.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = lambda(:)';
R = numel(lambda);
if nargin < 4 || isempty(Kr)
    Kr = Inf(1, R);
end
Kr = Kr(:)';
if ~isa(mu, 'function_handle')
    line_error(mfilename, 'mu must be a function handle mu(n) on the per-class count vector.');
end
if any(~isfinite(lambda)) || any(lambda < 0)
    line_error(mfilename, 'lambda must be finite and nonnegative.');
end
ext = min(Kr, K);
ext(lambda <= 0) = 0;
if any(~isfinite(ext))
    line_error(mfilename, 'the admissible set is infinite: give a finite total limit K or a finite limit for every class with traffic.');
end
ext = round(ext);
dims = ext + 1;
ngrid = prod(dims);
strides = [1, cumprod(dims(1:end-1))];
lin0 = (0:ngrid-1)';
counts = zeros(ngrid, R);
for r = 1:R
    counts(:, r) = mod(floor(lin0 / strides(r)), dims(r));
end
adm = sum(counts, 2) <= K;
[~, ord] = sort(sum(counts, 2));
g = zeros(ngrid, 1);
xi = zeros(ngrid, R);
muv = zeros(ngrid, 1);
g(1) = 1;
for kk = 2:ngrid
    k = ord(kk);
    if ~adm(k)
        continue
    end
    n = counts(k, :);
    muv(k) = double(mu(n));
    if ~(muv(k) > 0) || ~isfinite(muv(k))
        line_error(mfilename, sprintf('mu(n) must be positive and finite on every admissible nonempty state (got %g at n = %s).', muv(k), mat2str(n)));
    end
    pos = find(n > 0);
    s = 0;
    for r = pos
        s = s + lambda(r) * g(k - strides(r));
    end
    g(k) = s / muv(k);
    for j = 1:R
        t = 0;
        for r = pos
            t = t + lambda(r) * xi(k - strides(r), j);
        end
        if n(j) > 0
            kj = k - strides(j);
            if muv(k) - muv(kj) > 1e-12 * max(1, muv(k))
                t = t + lambda(j) * g(kj);
            end
        end
        xi(k, j) = t / muv(k);
    end
end
Gt = sum(g);
p = g / Gt;
P0 = p(1);
Q = (counts' * p)';
Usir = sum(xi, 1) / Gt;
B = zeros(1, R);
tot = sum(counts, 2);
for r = 1:R
    blocked = adm & (tot >= K | counts(:, r) >= Kr(r));
    B(r) = sum(p(blocked));
end
Xadm = lambda .* (1 - B);
end
