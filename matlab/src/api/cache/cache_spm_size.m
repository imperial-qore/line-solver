%{ @file cache_spm_size.m
 %  @brief Ray (WKB) asymptotic expansion of the cost-capped cache normalizing constant
 %
 %  @author LINE Development Team
%}

%{
 % @brief Approximates the cost-constrained cache normalizing constant E(m,k) by the ray expansion
 %
 % @details
 % Evaluates the geometrical-optics (WKB) asymptotic expansion of the cost-capped
 % normalizing constant computed exactly by cache_erec(gamma,m,sigma,k), and
 % returns it in the SAME normalization, so that the two are interchangeable.
 % This is the item-size extension of retrieval_rayint, which carries the
 % size-free expansion; call that one when there are no storage costs.
 %
 % Writing E = prod_j m_j! * H, the size-free recursion
 %   E(m,n) = E(m,n-1) + sum_j gamma_{n,j} m_j E(m-1_j,n-1),  E(0,0)=1
 % relaxes to H ~ exp(phi/eps) with n = y/eps, m_j = x_j/eps, whose eikonal
 % e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_j} carries the ray constants
 % xi_j = e^{-phi_j}. With per-item storage costs sigma_i and per-list cost caps
 % k_j the recursion gains the cost coordinate,
 %   E(m,k) = E_i(m,k) + sum_j m_j gamma_ij E_i(m-1_j, k-sigma_i 1_j),
 % so the shift 1_j becomes e_j(y) = (1_j, s(y) 1_j) in the enlarged space
 % X = (x,kappa) and the eikonal picks up the size tilt
 %   e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_{x_j} - s(y) phi_{kappa_j}},
 % with the second family of ray constants zeta_j = e^{-phi_{kappa_j}}. The rays
 % integrate to the discrete saddle point of the product generating function
 %   sum_{m,k} H(m,k) prod_j z_j^{m_j} w_j^{k_j}
 %       = prod_i ( 1 + sum_j gamma_ij z_j w_j^{sigma_i} ),
 % namely, with D_i = 1 + sum_j gamma_ij xi_j zeta_j^{sigma_i} and
 % Psi = sum_i log D_i,
 %   m_j = sum_i gamma_ij xi_j zeta_j^{sigma_i} / D_i,
 %   k_j = sum_i sigma_i gamma_ij xi_j zeta_j^{sigma_i} / D_i,
 %   log H(m,k) ~ Psi - sum_j m_j log xi_j - sum_j k_j log zeta_j
 %                - (d/2) log(2 pi) - (1/2) log det grad^2 Psi,
 % where d is the number of saddle coordinates and, with
 % pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i and
 % Q^i_{jl} = delta_{jl} pi_ij - pi_ij pi_il,
 %   grad^2 Psi = sum_i [1; sigma_i] [1; sigma_i]' (x) Q^i .
 % Setting zeta_j = 1 recovers the size-free expansion exactly.
 %
 % CAPS ARE CUMULATIVE. cache_erec sums over the states of cost AT MOST k_j, so
 % this function does the same by default ('atmost'). The shadow price
 % eta_j = log zeta_j <= 0 obeys complementary slackness: a list whose
 % unconstrained mean cost already meets its cap is SLACK, keeps zeta_j = 1, and
 % drops out of the saddle, which then degenerates continuously to the size-free
 % expansion; a list whose cap BINDS sits at eta_j < 0, and the attainable costs
 % below the cap decay geometrically, contributing the amplitude factor
 % 1/(1-zeta_j^d_j), with d_j the span of the cost lattice described below. Pass
 % 'exact' to obtain instead the constant resolving the cost exactly at k_j, which
 % is the raw Laplace formula above with no such factor.
 %
 % THE TRANSITION IS RESOLVED UNIFORMLY. Neither factor holds for a cap within a
 % few standard deviations of the mean cost: 1/(1-zeta_j^d_j) diverges from the
 % binding side and the slack factor 1 misses a probability near 1/2. With the
 % other binding costs held at their caps, the sum over the costs of list j below
 % k_j is a conditional tail probability, and it is evaluated by the saddle-point
 % tail formula (Lugannani-Rice, in Daniels' lattice form and Skovgaard's
 % conditional form)
 %   P_j = Phi(-w) + phi(w) (1/u - 1/w),   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
 %   u = (1 - zeta_j^d_j)/d_j * sqrt(det H1 / det H0),
 % where f1, H1 and eta_j belong to the saddle resolving the cost of list j at k_j
 % and f0, H0 to the one leaving it free. P_j tends to the geometric factor far on
 % the binding side and to 1 far on the slack side. The lists are corrected one at
 % a time, so the correlation between two costs is neglected when two caps sit in
 % their transitions at once.
 %
 % THE COST LIVES ON A LATTICE. The cost of list j is a sum of m_j sizes, so it
 % takes the values lo_j + d_j*Z, with lo_j the cost of its m_j cheapest items and
 % d_j the gcd of the DIFFERENCES between the sizes the list can hold. This is not
 % the gcd of the sizes: {1,3} has gcd 1 and reaches only the costs of the parity
 % of m_j. A cap between two attainable costs is the attainable cost below it, the
 % exact-cost constant is zero off the lattice, and the density of the Laplace
 % formula is multiplied by d_j. A divisor common to all the sizes is divided out
 % first, which is an exact reduction.
 %
 % SIZE DIVERSITY IS REQUIRED. The Hessian integrand [1;sigma_i][1;sigma_i]' (x) Q^i
 % has rank h, not 2h, so grad^2 Psi is nonsingular only if the sizes actually vary.
 % This is not an artefact: a list that can hold a single size has cost sigma*m_j
 % identically and its cap carries no information. Such a list is answered exactly
 % (slack, or zero when the cap cannot be met) and gets no cost coordinate; when
 % that holds for every list the size-free expansion is returned.
 %
 % A CAP AT THE LEAST COST PINS THE LIST. At k_j = lo_j, and in 'exact' mode also at
 % the greatest cost, the saddle escapes to infinity but the list is fixed by hand:
 % it holds every item cheaper than its m_j-th cheapest size s and fills up from the
 % items of size s alone. The items so fixed leave the problem with their weight
 % (occupancy 1), the list is left with a single size, and out.zeta is 0 for it.
 % An item that no remaining list can hold drops out too, and the reduced problem
 % has the boundaries of the original one: no state when the lists need more items
 % than are left, and the same refusal as sum(m) = n when they need all of them.
 % A list with exactly as many items within reach as slots holds them all, whatever
 % its cap, and leaves the problem the same way.
 %
 % THE LISTS SHARE THE ITEMS. Caps that each list can meet alone need not be met
 % together. A list confined to one size claims m_j items of it, and the lists
 % whose cost varies draw on what is left: a set S of them needs sum_S m_j items
 % costing at most sum_S k_j, against the cheapest items left (and at least that
 % much against the dearest, when the cost is resolved exactly). The least cost is
 % convex in the number of items, so it is enough to take the lists in order of cap
 % per slot k_j/m_j and test the leading sets. Where a test fails there is no state
 % and the constant is zero. Where one holds with equality some items are held in
 % every state by lists that share them, a full cache within the cache: the saddle
 % is at infinity as at sum(m) = n, and the call is refused the same way. The same
 % test guards the auxiliary saddles of the transition correction. It is exact when
 % every list can hold every item that can be cached; where gamma has other zeros
 % the items within reach of each set are counted, which keeps both verdicts right
 % but can miss a case.
 %
 % OCCUPANCY. out.pij is the saddle occupancy
 % pi_il = gamma_il zeta_l^{sigma_i} xi_l / D_i and out.K its per-list cost. These
 % are EXACT-COST quantities: the saddle conditions are sum_i pi_ij = m_j and
 % sum_i sigma_i pi_ij = k_j, so out.K equals the cap exactly on every binding
 % list. Under cumulative caps the true mean cost is strictly below the cap; use
 % cache_cost and cache_prob_erec for that.
 %
 % ACCURACY. The expansion is O(1/n) at fixed occupancy, uniformly in the cap of
 % any one list: the observed error in log E is around 5e-3 at n = 200, binding,
 % slack or in between, and halves at each doubling of n. Two regions are outside
 % that statement. A cap one or two attainable costs above the least cost leaves
 % few states and an error near 0.1 in log E whatever n is. Two caps in their
 % transitions at once leave a relative error of the order of the correlation
 % between the two costs, a few per cent. out.zeta and out.binding report where
 % the saddle sits.
 %
 % @par Syntax:
 % @code
 % E = cache_spm_size(gamma, m, sigma, k)
 % E = cache_spm_size(gamma, m, sigma, k, costmode)
 % [E, logE, out] = cache_spm_size(...)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>gamma<td>Item popularity probabilities (access factors), n x h
 % <tr><td>m<td>Cache list capacities, 1 x h
 % <tr><td>sigma<td>Item storage costs (sizes), 1 x n, positive integers
 % <tr><td>k<td>Per-list storage cost caps, 1 x h, non-negative integers
 % <tr><td>costmode<td>(Optional) 'atmost' (default, matches cache_erec) or 'exact'
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>E<td>Normalizing constant, same normalization as cache_erec (Inf on overflow; use logE)
 % <tr><td>logE<td>Natural logarithm of E, safe for large n
 % <tr><td>out<td>Struct with xi, zeta, binding, pij, K, phi, logdetSigma, span (of the cost lattice), method, relerrEst, iter
 % </table>
 %
 % @par References:
 % G. Casale, N. Gast, "Performance Analysis Methods for List-Based Caches With
 % Non-Uniform Access", IEEE/ACM Trans. Networking 29(2), 2021 (product form and
 % the cost-capped recursion, Sec. IX); G. Casale, "Accelerating Performance
 % Inference over Closed Systems by Asymptotic Methods", ACM SIGMETRICS, 2017
 % (the asymptotic expansion of the normalizing constant integral).
 %
 % @see cache_erec, cache_cost, cache_prob_erec, retrieval_rayint, cache_spm
%}
function [E, logE, out] = cache_spm_size(gamma, m, sigma, k, costmode)

if nargin < 4
    line_error(mfilename, ['Four arguments are required: the access factors, the list ' ...
        'capacities, the item sizes and the cost caps. Use retrieval_rayint for the ' ...
        'size-free expansion.']);
end
if ~ismatrix(gamma) || isempty(gamma)
    line_error(mfilename, 'The access factors must be a non-empty n x h matrix.');
end
[n0, h0] = size(gamma);
m = m(:).';
if numel(m) ~= h0
    line_error(mfilename, 'The capacity vector must have one entry per cache list (%d given, %d expected).', numel(m), h0);
end
if any(m < 0) || any(abs(m - round(m)) > 0)
    line_error(mfilename, 'List capacities must be non-negative integers.');
end
if isempty(sigma) || isempty(k)
    line_error(mfilename, ['The item sizes and the cost caps are both required. Use ' ...
        'retrieval_rayint for the size-free expansion.']);
else
    sigma = sigma(:).'; k = k(:).';
    if numel(sigma) ~= n0
        line_error(mfilename, 'The item size vector must have one entry per item.');
    end
    if numel(k) ~= h0
        line_error(mfilename, 'The cost cap vector must have one entry per cache list.');
    end
    if any(sigma <= 0) || any(abs(sigma - round(sigma)) > 0)
        line_error(mfilename, 'Item sizes must be positive integers.');
    end
    if any(abs(k - round(k)) > 0)
        line_error(mfilename, 'Storage cost caps must be integers.');
    end
end
capped = true;      % cleared below when a single item size makes the cap uninformative
if nargin < 5 || isempty(costmode)
    costmode = 'atmost';
end
costmode = lower(costmode);
if ~any(strcmp(costmode, {'atmost','exact'}))
    line_error(mfilename, 'The cost mode must be ''atmost'' or ''exact'' (''%s'' given).', costmode);
end

out = struct('xi', zeros(1,h0), 'zeta', ones(1,h0), 'binding', false(1,h0), ...
             'pij', [], 'K', zeros(1,h0), 'phi', NaN, 'logdetSigma', NaN, ...
             'span', 1, 'method', '', 'relerrEst', NaN, 'iter', 0);
out.pij = [ones(n0,1), zeros(n0,h0)];

% --- boundaries, matching cache_erec ---
if sum(m) > n0 || (capped && any(k < 0))
    E = 0; logE = -Inf; out.method = 'boundary'; return
end
if sum(m) == 0
    E = 1; logE = 0; out.method = 'boundary';
    if capped && strcmp(costmode,'exact') && any(k > 0)
        E = 0; logE = -Inf;
    end
    return
end

% --- items that can never be cached and lists of zero capacity drop out ---
alive = sum(gamma, 2) > 0;
live  = m > 0;
G = gamma(alive, live);
mk = m(live);
hk = numel(mk);
n  = size(G, 1);
sg = sigma(alive);
kk = k(live);
if sum(mk) > n
    E = 0; logE = -Inf; out.method = 'boundary'; return
end
if sum(mk) == n
    line_error(mfilename, ['The expansion requires sum(m) < n: at sum(m) = n the saddle point ' ...
        'escapes to infinity. Use cache_erec for a full cache.']);
end

% --- exact reductions on the cost lattice ---
logfix = 0;                         % weight of the items a pinning cap fixes
fixitem = zeros(1,0);  fixlist = zeros(1,0);  pinlist = zeros(1,0);
aidx = reshape(find(alive), 1, []);     % original index of each item still in the problem
lidx = reshape(find(live), 1, []);      % original index of each list still in the problem
dl = zeros(1,hk);                   % span of the cost lattice of list j (0: a single size)
hi = zeros(1,hk);                   % dearest load list j can hold
if capped
    unit = sg(1);
    for i = 2:n
        unit = gcd(unit, sg(i));
    end
    out.span = unit;
    if strcmp(costmode, 'exact') && any(mod(kk, unit) ~= 0)
        E = 0; logE = -Inf; out.method = 'lattice'; return   % unreachable off the sublattice
    end
    sg = sg / unit;
    kk = floor(kk / unit);
    % Per list: feasibility (the m_j cheapest and dearest reachable items bound the
    % cost), the lattice its cost lives on, and the caps that pin it. The cost of
    % list j is a sum of m_j sizes, so it lives on lo_j + d_j*Z with d_j the gcd of
    % the DIFFERENCES between the sizes the list can hold: sizes {1,3} have gcd 1
    % and yet reach only the costs of the parity of m_j. A cap between two
    % attainable costs is the same cap as the attainable cost below it. A cap AT
    % the least cost (or, resolved exactly, at the greatest) leaves the saddle at
    % infinity, but fixes the list by hand: it must hold every item cheaper than
    % its m_j-th cheapest size s, and fills up from the items of size s alone. The
    % items so fixed leave the problem with their weight, and the list keeps a
    % single size, hence no cost coordinate. Fixing items changes what the other
    % lists can reach, so the pass repeats until nothing moves.
    fix = zeros(1,n);               % fix(i) = j: every admissible state holds item i in list j
    pin = false(1,hk);              % lists capped at an extreme of their cost
    changed = true;
    while changed
        changed = false;
        for j = 1:hk
            mj = mk(j);
            if mj == 0
                continue
            end
            idx = find(G(:,j).' > 0 & fix == 0);
            if numel(idx) < mj
                E = 0; logE = -Inf; out.method = 'boundary'; return
            end
            srt = sort(sg(idx));
            lo  = sum(srt(1:mj));
            top = sum(srt(end-mj+1:end));
            if lo > kk(j)
                E = 0; logE = -Inf; out.method = 'boundary'; return
            end
            if strcmp(costmode, 'exact') && top < kk(j)
                E = 0; logE = -Inf; out.method = 'boundary'; return
            end
            dj = 0;
            for i = 2:numel(srt)
                dj = gcd(dj, srt(i) - srt(1));
            end
            dl(j) = dj;
            hi(j) = top;
            pinned = false;
            if dj > 0                   % a single size leaves no cost to resolve: m_j times it
                off = mod(kk(j) - lo, dj);
                if off ~= 0
                    if strcmp(costmode, 'exact')
                        out.span = unit * dj;
                        E = 0; logE = -Inf; out.method = 'lattice'; return   % unreachable off the sublattice
                    end
                    kk(j) = kk(j) - off;
                end
                if kk(j) == lo
                    spin = srt(mj);
                    must = idx(sg(idx) < spin);
                    pinned = true;
                elseif strcmp(costmode, 'exact') && kk(j) == top
                    spin = srt(end-mj+1);
                    must = idx(sg(idx) > spin);
                    pinned = true;
                end
            end
            if ~pinned
                if numel(idx) == mj
                    % as many items within reach as slots: the list holds them
                    % all, whatever its cap
                    logfix = logfix + sum(log(G(idx,j)));
                    fix(idx) = j;
                    mk(j) = 0;
                    changed = true;
                end
                continue
            end
            same = idx(sg(idx) == spin);
            if numel(same) == mj - numel(must)
                must = [must, same];    %#ok<AGROW> the list is fully determined
            end
            logfix = logfix + sum(log(G(must,j)));
            fix(must) = j;
            G(sg ~= spin, j) = 0;
            mk(j) = mk(j) - numel(must);
            kk(j) = kk(j) - sum(sg(must));
            pin(j) = true;
            changed = true;
        end
    end
    fixitem = aidx(fix > 0);
    fixlist = lidx(fix(fix > 0));
    pinlist = lidx(pin);
    cols = mk > 0;
    % a pinning cap confines its list to one size, which can leave an item with no
    % list to go to: such an item drops out like one that could never be cached
    rows = fix == 0 & reshape(any(G(:,cols) > 0, 2), 1, []);
    G = G(rows, cols);
    sg = sg(rows);
    aidx = aidx(rows);
    lidx = lidx(cols);
    mk = mk(cols);  kk = kk(cols);  dl = dl(cols);  hi = hi(cols);
    n  = size(G, 1);
    hk = numel(mk);
    lat = 0;
    for j = 1:hk
        lat = gcd(lat, dl(j));
    end
    out.span = unit * max(lat, 1);
    if hk == 0
        % every list is fully determined: the constant is the weight of that one state
        logE = logfix + sum(gammaln(m + 1));
        E = exp(logE);
        pij = zeros(n0, h0+1);
        pij(sub2ind(size(pij), fixitem, 1 + fixlist)) = 1;
        pij(:,1) = 1 - sum(pij(:,2:end), 2);
        ze = ones(1,h0);    ze(pinlist) = 0;
        bd = false(1,h0);   bd(pinlist) = true;
        out.zeta = ze;  out.binding = bd;  out.pij = pij;
        out.K = sigma * pij(:,2:end);
        out.phi = logfix;  out.relerrEst = 0;  out.method = 'boundary';
        return
    end
    % the boundaries of the reduced problem are those of the original one
    if sum(mk) > n
        E = 0; logE = -Inf; out.method = 'boundary'; return
    end
    if sum(mk) == n
        line_error(mfilename, ['The expansion requires sum(m) < n: at sum(m) = n the saddle point ' ...
            'escapes to infinity. Here the cost caps leave the lists exactly as many items as ' ...
            'they hold. Use cache_erec for a full cache.']);
    end
    % the lists share the items, so the caps can be met one by one and not together
    if strcmp(costmode, 'exact')
        kmin = kk;
    else
        kmin = -Inf(1, hk);
    end
    joint = local_joint(G, sg, mk, kk, kmin, dl);
    if joint == 1
        E = 0; logE = -Inf; out.method = 'boundary'; return
    end
    if joint == 2
        line_error(mfilename, ['The cost caps are tight jointly across the lists: some lists can ' ...
            'only be filled by holding between them every item of the sizes they share, so that ' ...
            'part of the cache is full and the saddle point escapes to infinity. Use cache_erec, ' ...
            'which is exact.']);
    end
    % a single item size makes the cost of list j equal to sigma*m_j identically,
    % so the cap carries no information and the 2h saddle is singular (rank h)
    if all(sg == sg(1))
        cost = sg(1) * mk;
        if strcmp(costmode, 'exact')
            feasible = all(cost == kk);
        else
            feasible = all(cost <= kk);
        end
        if ~feasible
            E = 0; logE = -Inf; out.method = 'uniform-size'; return
        end
        capped = false;                    % fall through to the size-free expansion
        % 'uniform-size' says that the items GIVEN share one size; a pinning cap
        % that leaves a single size is still the size-tilted problem
        if any(pin)
            out.method = 'spm-size';
        else
            out.method = 'uniform-size';
        end
    end
end
free = dl > 0;                      % lists whose cost is not fixed by their occupancy

% --- saddle point ---
if capped
    [th, et, bind, it, P, D] = local_saddle_cost(G, mk, sg, kk, strcmp(costmode,'atmost'), free);
    % reshape, because at h = 1 find() returns 0x0 rather than a 1x0 row, and the
    % empty matrix product (0x1)*(1x0) is EMPTY rather than zero -- which silently
    % turns phi into [] instead of erroring. Sum elementwise for the same reason.
    ix  = reshape(find(bind), 1, []);
    dof = hk + numel(ix);
    phi = sum(log(D)) - sum(mk.*th) - sum(kk(ix).*et(ix));
    Sig = local_hessian_cost(P, sg, ix);
    logdet = local_logdet(Sig);
    logH = phi - (dof/2)*log(2*pi) - 0.5*logdet;
    logH = logH + sum(log(dl(ix)));               % one attainable cost every d_j units
    if strcmp(costmode, 'atmost')
        % resummation of the attainable costs below the cap, ratio zeta_j^{d_j}
        logH = logH - sum(log(-expm1(dl(ix).*et(ix))));
        logH = logH + local_uniform(G, mk, sg, kk, dl, hi, free, et, bind, P, phi, logdet);
    end
    if isempty(out.method)
        out.method = 'spm-size';
    end
else
    [th, it, P, D] = local_saddle(G, mk);
    et   = zeros(1, hk);
    bind = false(1, hk);
    phi  = sum(log(D)) - sum(mk.*th);
    Sig  = local_hessian_cost(P, zeros(1,n), []);
    logdet = local_logdet(Sig);
    logH = phi - (hk/2)*log(2*pi) - 0.5*logdet;
    if isempty(out.method)
        out.method = 'spm';
    end
end

logH = logH + logfix;                    % weight of the items fixed by a pinning cap
logE = logH + sum(gammaln(m + 1));       % back to the cache_erec normalization
E    = exp(logE);

% --- ray quantities, reported on the original item and list indexing ---
xi = zeros(1,h0);   xi(lidx)   = exp(th);
ze = ones(1,h0);    ze(lidx)   = exp(et/unit);
bd = false(1,h0);   bd(lidx)   = bind;
ze(pinlist) = 0;    bd(pinlist) = true;  % a pinning cap is the limit zeta_j -> 0
pij = zeros(n0, h0+1);
pij(aidx, 1 + lidx) = P;
pij(sub2ind(size(pij), fixitem, 1 + fixlist)) = 1;
pij(:,1) = 1 - sum(pij(:,2:end), 2);
out.xi = xi;  out.zeta = ze;  out.binding = bd;  out.pij = pij;
out.K = sigma * pij(:,2:end);
out.phi = phi + logfix;  out.logdetSigma = logdet;  out.iter = it;
out.relerrEst = 0.14*(1/min(mk) + 1/(n - sum(mk)));
if min([mk, n - sum(mk)]) < 2
    line_warning(mfilename, ['The smallest occupancy is %d, so the expansion is only ' ...
        'qualitative here (estimated relative error %.0f%%); cache_erec is exact.\n'], ...
        min([mk, n - sum(mk)]), 100*out.relerrEst);
end
end

% ---------------------------------------------------------------------------

function st = local_joint(G, sg, mk, kmax, kmin, dl)
% Whether the costs can be met TOGETHER by lists that share the items.
%
% List j is to hold mk(j) items at a cost between kmin(j) and kmax(j) (equal when
% the cost is resolved exactly, infinite where there is no bound). Each list
% passes its own test on entry, against the items within its reach. That is not
% enough once two lists draw on the same items. A list confined to one size
% (dl == 0: pinned by its cap, or holding a single size from the start) claims mk
% items of that size; the claims on a size cannot exceed its items, and exhaust
% them only if those lists are a full cache of their own. What the claims leave is
% shared by the lists whose cost varies, and a set S of those needs sum_S mk items
% costing at most sum_S kmax. The least such cost is that of the cheapest items
% left, a convex function of their number, so over all the sets S the slack
% sum_S kmax minus that cost is least on a set of the form {j: kmax_j/mk_j < s}:
% the lists are taken in order of cap per slot and only the leading sets are
% examined. The lower bounds are tested the same way from above, with the dearest
% items and the lists in decreasing order of kmin_j/mk_j.
%
% Returns 0 when the saddle point is finite, 1 when no state is admissible, and 2
% when the costs are met only with some items held in every admissible state by
% lists that share them: a full cache within the cache, whose saddle point is at
% infinity. The test is exact when every list can hold every item of the sizes it
% is not excluded from by its cap; where gamma has other zeros the items within
% reach of the set are counted instead, which keeps both verdicts right but can
% miss a case.
n = size(G, 1);
reach = G > 0;
[sizes, ~, cls] = unique(sg(:));
sizes = sizes.';
nc = numel(sizes);
tight = false;
% claims of the lists confined to one size
claim = zeros(nc, 1);
held = false(n, 1);                 % items within reach of a confined list
for j = reshape(find(dl == 0), 1, [])
    c = cls(find(reach(:,j), 1));
    claim(c) = claim(c) + mk(j);
    held = held | reach(:,j);
end
room = accumarray(cls(held), 1, [nc 1]);
if any(claim > room)
    st = 1;
    return
end
if any(claim == room & claim > 0)
    tight = true;
end
% the lists whose cost varies, in order of cap per slot
for dearest = [false, true]
    if dearest
        kk = kmin;
    else
        kk = kmax;
    end
    seq = reshape(find(dl > 0 & isfinite(kk)), 1, []);
    ratio = kk(seq) ./ mk(seq);
    if dearest
        [~, ord] = sort(-ratio);
    else
        [~, ord] = sort(ratio);
    end
    seq = seq(ord);
    within = false(n, 1);           % items within reach of the leading lists
    need = 0;
    cap = 0;
    for j = seq
        within = within | reach(:,j);
        need = need + mk(j);
        cap = cap + kk(j);
        avail = min(accumarray(cls(within), 1, [nc 1]), ...
                    accumarray(cls(within | held), 1, [nc 1]) - claim).';
        if dearest
            avail = fliplr(avail);
            sz = fliplr(sizes);
        else
            sz = sizes;
        end
        before = [0, cumsum(avail(1:end-1))];
        total = before(end) + avail(end);
        if total < need
            st = 1;
            return
        end
        if total == need
            tight = true;
        end
        cost = sum(sz .* min(max(need - before, 0), avail));
        if (dearest && cost < cap) || (~dearest && cost > cap)
            st = 1;
            return
        end
        if cost == cap
            tight = true;
        end
    end
end
if tight
    st = 2;
else
    st = 0;
end
end

function [kmax, kmin] = local_resolved(tgtk, coords)
% Cost bounds of the saddle resolving the cost exactly on the lists COORDS only.
kmax = Inf(size(tgtk));
kmin = -Inf(size(tgtk));
kmax(coords) = tgtk(coords);
kmin(coords) = tgtk(coords);
end

function [th, it, P, D] = local_saddle(G, tgt)
% Size-free saddle: solve sum_i gamma_ij xi_j / D_i = m_j by Newton on
% theta = log xi. The objective sum_i log(1+sum_l gamma_il e^{theta_l}) - m'*theta
% is strictly convex, so the root is unique and damped Newton converges globally.
[~, h] = size(G);
th = local_theta0(G, tgt);
for it = 1:200
    [P, D] = local_occupancy(G, zeros(1,size(G,1)), th, zeros(1,h));
    g = sum(P,1) - tgt;
    if norm(g, inf) <= 1e-12*max(1, norm(tgt, inf))
        break
    end
    H = local_hessian_cost(P, zeros(1,size(G,1)), []);
    d = local_newton_step(H, g);
    th = th + local_damp(d)*d;
end
[P, D] = local_occupancy(G, zeros(1,size(G,1)), th, zeros(1,h));
end

function [th, et, bind, it, P, D] = local_saddle_cost(G, tgtm, sg, tgtk, cumulative, free)
% Cost-constrained saddle. Minimises the convex dual
%   f(theta,eta) = sum_i log D_i - m'*theta - k'*eta
% over eta <= 0 when the caps are cumulative, so that complementary slackness
% selects the binding lists; over all of R^{2h} when the cost is resolved exactly.
% Only the lists in FREE carry a cost coordinate: eta_j stays 0 on the others.
[n, h] = size(G);
th = local_theta0(G, tgtm);
et = zeros(1, h);
bind = free;
for it = 1:200
    [P, D] = local_occupancy(G, sg, th, et);
    gth = sum(P,1) - tgtm;
    get = sg*P - tgtk;
    if cumulative
        bind = free & ((et < 0) | (get > 0));   % at eta_j = 0 the cap binds when the mean cost exceeds it
    end
    ix = reshape(find(bind), 1, []);
    g  = [gth, get(ix)];
    if norm(g, inf) <= 1e-12*max(1, max(norm(tgtm,inf), norm(tgtk,inf)))
        break
    end
    H = local_hessian_cost(P, sg, ix);
    d = local_newton_step(H, g);
    step = local_damp(d);
    fcur = local_obj(G, sg, th, et, tgtm, tgtk, bind);
    % Backtrack until the dual decreases. The slack is essential, not cosmetic:
    % Newton reaches the floating-point floor of f in a handful of steps, and a
    % strict test then rejects every step and halves to zero without converging.
    ftol = 1e-12*(1 + abs(fcur));
    for ls = 1:40
        thn = th + step*d(1:h);
        etn = et;
        etn(ix) = et(ix) + step*d(h+1:end);
        if cumulative
            etn = min(etn, 0);
        end
        if local_obj(G, sg, thn, etn, tgtm, tgtk, bind) <= fcur + ftol
            break
        end
        step = step/2;
    end
    moved = max([abs(thn - th), abs(etn - et)]);
    th = thn;
    et = etn;
    if moved <= 1e-13                    % the iterate can no longer move: at the floor
        break
    end
end
[P, D] = local_occupancy(G, sg, th, et);
if cumulative
    bind = et < 0;
end
end

function th = local_theta0(G, tgt)
n = size(G,1);
slack = max(1 - sum(tgt)/n, 1e-9);
th = log(max(tgt, 1e-12) ./ max(sum(G,1)*slack, 1e-12));
end

function [P, D] = local_occupancy(G, sg, th, et)
% pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i, D_i = 1 + sum_j gamma_ij xi_j zeta_j^{sigma_i}
A = G .* exp(th + sg(:)*et);
D = 1 + sum(A, 2);
P = A ./ D;
end

function f = local_obj(G, sg, th, et, tgtm, tgtk, bind)
% Summed elementwise, not as a matrix product: at h = 1 with no binding list
% tgtk(bind) is 0x0 and (0x1)*(1x0) is EMPTY, which would make f [] and leave
% every line-search comparison false.
[~, D] = local_occupancy(G, sg, th, et);
f = sum(log(D)) - sum(tgtm.*th) - sum(tgtk(bind).*et(bind));
end

function H = local_hessian_cost(P, sg, ix)
% grad^2 Psi in (theta, eta), restricted to the free eta coordinates ix. Each
% block is sum_i w_i Q^i with Q^i = diag(pi_i) - pi_i pi_i' and w = 1, sigma, sigma^2.
Qw  = @(w) diag(sum(w(:).*P, 1)) - P.'*(w(:).*P);
Htt = Qw(ones(size(P,1),1));
if isempty(ix)
    H = Htt;
    return
end
Hte = Qw(sg(:));
Hee = Qw(sg(:).^2);
H = [Htt, Hte(:,ix); Hte(ix,:), Hee(ix,ix)];
end

function d = local_newton_step(H, g)
d = -(H\g.');
d = d.';
if ~all(isfinite(d))
    line_error(mfilename, ['The saddle-point Newton step is not finite. With item sizes this ' ...
        'is the rank-h degeneracy of the size-tilted Hessian: the sizes must genuinely vary ' ...
        'for the cost coordinate to carry information.']);
end
end

function step = local_damp(d)
step = 1;
while max(abs(step*d)) > 2               % keep the tilts within a factor e^2 per iteration
    step = step/2;
end
end

function ld = local_logdet(H)
[R, p] = chol((H + H.')/2);
if p ~= 0
    line_error('LINE:numerical:Singular', mfilename, ['The saddle-point Hessian is not positive definite; the ray map is ' ...
        'singular here. With item sizes this happens when the sizes do not vary over the items ' ...
        'the cache can hold, in which case the cost cap carries no information.']);
end
ld = 2*sum(log(diag(R)));
end

function corr = local_uniform(G, tgtm, sg, tgtk, dl, hi, free, et, bind, P, phi, logdet)
% Log of the uniform correction to the cumulative amplitude.
%
% The plain expansion treats a list as either binding (the costs below the cap
% resummed geometrically, a factor 1/(1-zeta_j^{d_j})) or slack (a factor 1).
% Neither holds when the cap sits within a few standard deviations of the mean
% cost: the factor blows up from the binding side and misses a probability near
% 1/2 from the slack side. With every other binding cost held at its cap, the sum
% over the costs of list j below k_j is a conditional tail probability, and its
% saddle-point form valid through the transition (Lugannani-Rice in the lattice
% form of Daniels, conditional form of Skovgaard) is
%   P_j = Phi(-w) + phi(w) (1/u - 1/w),
%   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
%   u = (1 - zeta_j^{d_j}) / d_j * sqrt(det H1 / det H0),
% where f1, H1, eta_j belong to the saddle resolving the cost of list j at k_j and
% f0, H0 to the one that leaves it free. Far on the binding side P_j -> phi(w)/u,
% which is the geometric factor already applied, so the correction there is
% P_j u / phi(w) = 1 + u (Phi(-w)/phi(w) - 1/w); on the slack side it is P_j
% itself. The lists are corrected one at a time.
%
% Below WTIE the two saddles nearly coincide and 1/u - 1/w is a difference of two
% large numbers; it is then taken from the same formula at the cap moved two such
% widths either way, where it is smooth. A slack cap more than ZFAR standard
% deviations above the mean cost leaves a tail below 1e-15, a factor 1.
WTIE = 0.02;
ZFAR = 8;
corr = 0;
for j = reshape(find(free), 1, [])
    withj = bind;
    withj(j) = true;
    if bind(j)
        without = bind;
        without(j) = false;
        [f0, ld0, ~, ok] = local_saddle_exact(G, tgtm, sg, tgtk, without);
        f1 = phi;  ld1 = logdet;  ej = et(j);
    else
        if tgtk(j) >= hi(j)
            continue                    % every load the list can hold fits under the cap
        end
        f0 = phi;  ld0 = logdet;
        % Gaussian screen: conditional variance of the cost of list j, as the
        % Schur complement of its coordinate in the Hessian at this saddle
        v = exp(local_logdet(local_hessian_cost(P, sg, reshape(find(withj), 1, []))) - logdet);
        if tgtk(j) - sg*P(:,j) > ZFAR*sqrt(v)
            continue
        end
        [kup, klo] = local_resolved(tgtk, withj);
        if local_joint(G, sg, tgtm, kup, klo, dl) ~= 0
            continue                    % jointly with the binding lists, likewise
        end
        [f1, ld1, etj, ok] = local_saddle_exact(G, tgtm, sg, tgtk, withj);
        ej = etj(j);
    end
    if ~ok
        continue
    end
    [a, ua] = local_tail_scales(f0, f1, ld0, ld1, ej, dl(j));
    if a >= WTIE
        if bind(j)
            val = 1 + ua*local_mills_excess(a);
        else
            val = 1 - local_npdf(a)*(local_mills_excess(a) + 1/ua);
        end
    else
        dk = 2*WTIE*exp(0.5*(ld1 - ld0));
        lam = 0;
        for sgn = [1, -1]
            kn = tgtk;
            kn(j) = kn(j) + sgn*dk;
            [kup, klo] = local_resolved(kn, withj);
            if local_joint(G, sg, tgtm, kup, klo, dl) ~= 0
                ok = false;             % the displaced cost is not attainable
                break
            end
            [f1n, ld1n, etn, okn] = local_saddle_exact(G, tgtm, sg, kn, withj);
            [an, uan] = local_tail_scales(f0, f1n, ld0, ld1n, etn(j), dl(j));
            ok = ok && okn && an > 0;
            if ok
                if etn(j) < 0
                    lam = lam + 0.5*(1/uan - 1/an);
                else
                    lam = lam - 0.5*(1/uan - 1/an);
                end
            end
        end
        if ~ok
            continue
        end
        if bind(j)
            val = ua*(local_mills(a) + lam);
        else
            val = 1 - local_npdf(a)*(local_mills(a) - lam);
        end
    end
    % the saddle-point tail formula is not confined to (0,1] on very small
    % problems; outside it the uniform term is dropped for this list
    if isfinite(val) && val > 0 && (bind(j) || val <= 1)
        corr = corr + log(val);
    end
end
end

function [f, ld, et, ok] = local_saddle_exact(G, tgtm, sg, tgtk, coords)
% Saddle resolving the cost exactly on the lists COORDS, free elsewhere. Returns
% the dual value, the log-determinant of its Hessian, eta, and whether the Newton
% iteration met the saddle conditions.
[th, et, ~, ~, P, D] = local_saddle_cost(G, tgtm, sg, tgtk, false, coords);
ix = reshape(find(coords), 1, []);
f = sum(log(D)) - sum(tgtm.*th) - sum(tgtk(ix).*et(ix));
get = sg*P - tgtk;
res = [sum(P,1) - tgtm, get(ix)];
ok = norm(res, inf) <= 1e-8*max(1, max(norm(tgtm,inf), norm(tgtk,inf)));
ld = local_logdet(local_hessian_cost(P, sg, ix));
end

function [a, ua] = local_tail_scales(f0, f1, ld0, ld1, ej, dj)
% |w| and |u| of the tail formula; both carry the sign of -eta_j.
a  = sqrt(max(2*(f0 - f1), 0));
ua = abs(expm1(dj*ej))/dj * exp(0.5*(ld1 - ld0));
end

function p = local_npdf(a)
p = exp(-0.5*a*a)/sqrt(2*pi);
end

function r = local_mills(a)
% Mills ratio Phi(-a)/phi(a) for a >= 0.
if a > 25
    r = local_mills_excess(a) + 1/a;
else
    r = 0.5*erfc(a/sqrt(2))/local_npdf(a);
end
end

function r = local_mills_excess(a)
% Phi(-a)/phi(a) - 1/a for a > 0, by its asymptotic series once a is large.
if a > 25
    a2 = a*a;
    r = (-1 + (3 - 15/a2)/a2)/(a2*a);
else
    r = local_mills(a) - 1/a;
end
end
