"""Ray (WKB) asymptotic expansion of the cost-capped cache normalizing constant.

Native-Python port of matlab/src/api/cache/cache_spm_size.m (and
jar/.../jline/api/cache/Cache_spm_size.java).

Approximates what ``cache_erec(gamma, m, sigma, k)`` computes exactly, in the
SAME normalization, so the two are interchangeable.  This is the item-size
extension of ``retrieval_rayint``, which carries the size-free expansion; call
that one when there are no storage costs.

Writing ``E = prod_j m_j! * H``, the size-free recursion::

    E(m,n) = E(m,n-1) + sum_j gamma_{n,j} m_j E(m-1_j,n-1),  E(0,0)=1

relaxes to ``H ~ exp(phi/eps)`` with ``n = y/eps``, ``m_j = x_j/eps``, whose
eikonal ``e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_j}`` carries the ray
constants ``xi_j = e^{-phi_j}``.  With per-item storage costs ``sigma_i`` and
per-list cost caps ``k_j`` the recursion gains the cost coordinate::

    E(m,k) = E_i(m,k) + sum_j m_j gamma_ij E_i(m-1_j, k-sigma_i 1_j),

so the shift ``1_j`` becomes ``e_j(y) = (1_j, s(y) 1_j)`` in the enlarged space
``X = (x,kappa)`` and the eikonal picks up the size tilt::

    e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_{x_j} - s(y) phi_{kappa_j}},

with the second family of ray constants ``zeta_j = e^{-phi_{kappa_j}}``.  The
rays integrate to the discrete saddle point of the product generating function::

    sum_{m,k} H(m,k) prod_j z_j^{m_j} w_j^{k_j}
        = prod_i ( 1 + sum_j gamma_ij z_j w_j^{sigma_i} ),

namely, with ``D_i = 1 + sum_j gamma_ij xi_j zeta_j^{sigma_i}`` and
``Psi = sum_i log D_i``::

    m_j = sum_i gamma_ij xi_j zeta_j^{sigma_i} / D_i
    k_j = sum_i sigma_i gamma_ij xi_j zeta_j^{sigma_i} / D_i
    log H(m,k) ~ Psi - sum_j m_j log xi_j - sum_j k_j log zeta_j
                 - (d/2) log(2 pi) - (1/2) log det grad^2 Psi

where ``d`` is the number of saddle coordinates and, with
``pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i`` and
``Q^i_{jl} = delta_{jl} pi_ij - pi_ij pi_il``::

    grad^2 Psi = sum_i [1; sigma_i] [1; sigma_i]' (x) Q^i

Setting ``zeta_j = 1`` recovers the size-free expansion exactly.

CAPS ARE CUMULATIVE.  ``cache_erec`` sums over the states of cost AT MOST
``k_j``, so this function does the same by default (``'atmost'``).  The shadow
price ``eta_j = log zeta_j <= 0`` obeys complementary slackness: a list whose
unconstrained mean cost already meets its cap is SLACK, keeps ``zeta_j = 1`` and
drops out of the saddle, which then degenerates continuously to the size-free
expansion; a list whose cap BINDS sits at ``eta_j < 0``, and the attainable
costs below the cap decay geometrically, contributing the amplitude factor
``1/(1-zeta_j^d_j)``, with ``d_j`` the span of the cost lattice described below.
Pass ``'exact'`` to obtain instead the constant resolving the cost exactly at
``k_j``, which is the raw Laplace formula above with no such factor.

THE TRANSITION IS RESOLVED UNIFORMLY.  Neither factor holds for a cap within a
few standard deviations of the mean cost: ``1/(1-zeta_j^d_j)`` diverges from the
binding side and the slack factor 1 misses a probability near 1/2.  With the
other binding costs held at their caps, the sum over the costs of list j below
``k_j`` is a conditional tail probability, and it is evaluated by the
saddle-point tail formula (Lugannani-Rice, in Daniels' lattice form and
Skovgaard's conditional form)::

    P_j = Phi(-w) + phi(w) (1/u - 1/w),   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
    u = (1 - zeta_j^d_j)/d_j * sqrt(det H1 / det H0),

where ``f1``, ``H1`` and ``eta_j`` belong to the saddle resolving the cost of
list j at ``k_j`` and ``f0``, ``H0`` to the one leaving it free.  ``P_j`` tends
to the geometric factor far on the binding side and to 1 far on the slack side.
The lists are corrected one at a time, so the correlation between two costs is
neglected when two caps sit in their transitions at once.

THE COST LIVES ON A LATTICE.  The cost of list j is a sum of ``m_j`` sizes, so it
takes the values ``lo_j + d_j*Z``, with ``lo_j`` the cost of its ``m_j`` cheapest
items and ``d_j`` the gcd of the DIFFERENCES between the sizes the list can
hold.  This is not the gcd of the sizes: ``{1,3}`` has gcd 1 and reaches only the
costs of the parity of ``m_j``.  A cap between two attainable costs is the
attainable cost below it, the exact-cost constant is zero off the lattice, and
the density of the Laplace formula is multiplied by ``d_j``.  A divisor common to
all the sizes is divided out first, which is an exact reduction.

SIZE DIVERSITY IS REQUIRED.  The Hessian integrand
``[1;sigma_i][1;sigma_i]' (x) Q^i`` has rank ``h``, not ``2h``, so
``grad^2 Psi`` is nonsingular only if the sizes actually vary.  This is not an
artefact: a list that can hold a single size has cost ``sigma*m_j`` identically
and its cap carries no information.  Such a list is answered exactly (slack, or
zero when the cap cannot be met) and gets no cost coordinate; when that holds
for every list the size-free expansion is returned.

A CAP AT THE LEAST COST PINS THE LIST.  At ``k_j = lo_j``, and in ``'exact'``
mode also at the greatest cost, the saddle escapes to infinity but the list is
fixed by hand: it holds every item cheaper than its ``m_j``-th cheapest size
``s`` and fills up from the items of size ``s`` alone.  The items so fixed leave
the problem with their weight (occupancy 1), the list is left with a single
size, and ``out.zeta`` is 0 for it.  An item that no remaining list can hold
drops out too, and the reduced problem has the boundaries of the original one:
no state when the lists need more items than are left, and the same refusal as
``sum(m) = n`` when they need all of them.  A list with exactly as many items
within reach as slots holds them all, whatever its cap, and leaves the problem
the same way.

THE LISTS SHARE THE ITEMS.  Caps that each list can meet alone need not be met
together.  A list confined to one size claims ``m_j`` items of it, and the lists
whose cost varies draw on what is left: a set ``S`` of them needs ``sum_S m_j``
items costing at most ``sum_S k_j``, against the cheapest items left (and at
least that much against the dearest, when the cost is resolved exactly).  The
least cost is convex in the number of items, so it is enough to take the lists
in order of cap per slot ``k_j/m_j`` and test the leading sets.  Where a test
fails there is no state and the constant is zero.  Where one holds with equality
some items are held in every state by lists that share them, a full cache within
the cache: the saddle is at infinity as at ``sum(m) = n``, and the call is
refused the same way.  The same test guards the auxiliary saddles of the
transition correction.  It is exact when every list can hold every item that can
be cached; where ``gamma`` has other zeros the items within reach of each set
are counted, which keeps both verdicts right but can miss a case.

OCCUPANCY.  ``out.pij`` is the saddle occupancy
``pi_il = gamma_il xi_l zeta_l^{sigma_i} / D_i`` and ``out.K`` its per-list cost.
These are EXACT-COST quantities: the saddle conditions are
``sum_i pi_ij = m_j`` and ``sum_i sigma_i pi_ij = k_j``, so ``out.K`` equals the
cap exactly on every binding list.  Under cumulative caps the true mean cost is
strictly below the cap; use ``cache_cost`` and ``cache_prob_erec`` for that.

ACCURACY.  The expansion is ``O(1/n)`` at fixed occupancy, uniformly in the cap
of any one list: the observed error in ``log E`` is around ``5e-3`` at
``n = 200``, binding, slack or in between, and halves at each doubling of ``n``.
Two regions are outside that statement.  A cap one or two attainable costs above
the least cost leaves few states and an error near 0.1 in ``log E`` whatever
``n`` is.  Two caps in their transitions at once leave a relative error of the
order of the correlation between the two costs, a few per cent.  ``out.zeta``
and ``out.binding`` report where the saddle sits.
"""
import warnings
from math import gcd
from types import SimpleNamespace

import numpy as np
from scipy.special import erfc, gammaln
from line_solver.api.io.errors import LineNumericalError, LineNumericalValueError


def cache_spm_size(gamma, m, sigma, k, costmode='atmost'):
    """Ray expansion of the cost-capped cache normalizing constant.

    Parameters
    ----------
    gamma : ndarray (n, h)
        Item popularity probabilities (access factors).
    m : ndarray (h,)
        Cache list capacities, non-negative integers.
    sigma : ndarray (n,)
        Item storage costs (sizes), positive integers.
    k : ndarray (h,)
        Per-list storage cost caps, integers.
    costmode : {'atmost', 'exact'}
        ``'atmost'`` (default) matches ``cache_erec``; ``'exact'`` resolves the
        cost exactly at ``k``.

    Returns
    -------
    E : float
        Normalizing constant, same normalization as ``cache_erec`` (may
        overflow; use ``logE``).
    logE : float
        Natural logarithm of ``E``.
    out : SimpleNamespace
        ``xi``, ``zeta``, ``binding``, ``pij``, ``K``, ``phi``,
        ``logdetSigma``, ``span`` (of the cost lattice), ``method``,
        ``relerrEst``, ``iter``.
    """
    gamma = np.asarray(gamma, dtype=float)
    if gamma.ndim != 2 or gamma.size == 0:
        raise ValueError("cache_spm_size: the access factors must be a non-empty n x h matrix.")
    n0, h0 = gamma.shape
    m = np.asarray(m, dtype=float).ravel()
    if m.size != h0:
        raise ValueError("cache_spm_size: the capacity vector must have one entry per cache "
                         "list (%d given, %d expected)." % (m.size, h0))
    if np.any(m < 0) or np.any(np.abs(m - np.rint(m)) > 0):
        raise ValueError("cache_spm_size: list capacities must be non-negative integers.")
    if sigma is None or k is None:
        raise ValueError("cache_spm_size: the item sizes and the cost caps are both required. "
                         "Use retrieval_rayint for the size-free expansion.")
    sigma = np.asarray(sigma, dtype=float).ravel()
    k = np.asarray(k, dtype=float).ravel()
    if sigma.size == 0 or k.size == 0:
        raise ValueError("cache_spm_size: the item sizes and the cost caps are both required. "
                         "Use retrieval_rayint for the size-free expansion.")
    if sigma.size != n0:
        raise ValueError("cache_spm_size: the item size vector must have one entry per item.")
    if k.size != h0:
        raise ValueError("cache_spm_size: the cost cap vector must have one entry per cache list.")
    if np.any(sigma <= 0) or np.any(np.abs(sigma - np.rint(sigma)) > 0):
        raise ValueError("cache_spm_size: item sizes must be positive integers.")
    if np.any(np.abs(k - np.rint(k)) > 0):
        raise ValueError("cache_spm_size: storage cost caps must be integers.")
    costmode = str(costmode).lower()
    if costmode not in ('atmost', 'exact'):
        raise ValueError("cache_spm_size: the cost mode must be 'atmost' or 'exact' "
                         "('%s' given)." % costmode)
    capped = True   # cleared below when a single item size makes the cap uninformative

    out = SimpleNamespace(xi=np.zeros(h0), zeta=np.ones(h0), binding=np.zeros(h0, dtype=bool),
                          pij=np.hstack([np.ones((n0, 1)), np.zeros((n0, h0))]),
                          K=np.zeros(h0), phi=np.nan, logdetSigma=np.nan, span=1,
                          method='', relerrEst=np.nan, iter=0)

    # --- boundaries, matching cache_erec ---
    if m.sum() > n0 or np.any(k < 0):
        out.method = 'boundary'
        return 0.0, -np.inf, out
    if m.sum() == 0:
        out.method = 'boundary'
        if costmode == 'exact' and np.any(k > 0):
            return 0.0, -np.inf, out
        return 1.0, 0.0, out

    # --- items that can never be cached and lists of zero capacity drop out ---
    alive = gamma.sum(axis=1) > 0
    live = m > 0
    G = gamma[np.ix_(alive, live)]
    mk = m[live]
    hk = int(mk.size)
    n = int(G.shape[0])
    sg = sigma[alive]
    kk = k[live]
    if mk.sum() > n:
        out.method = 'boundary'
        return 0.0, -np.inf, out
    if mk.sum() == n:
        raise ValueError("cache_spm_size: the expansion requires sum(m) < n; at sum(m) = n the "
                         "saddle point escapes to infinity. Use cache_erec for a full cache.")

    # --- exact reductions on the cost lattice ---
    unit = 0
    for s in sg:
        unit = gcd(unit, int(s))
    out.span = unit
    if costmode == 'exact' and np.any(np.mod(kk, unit) != 0):
        out.method = 'lattice'      # unreachable off the sublattice
        return 0.0, -np.inf, out
    sg = sg / unit
    kk = np.floor(kk / unit)
    # Per list: feasibility (the m_j cheapest and dearest reachable items bound the
    # cost), the lattice its cost lives on, and the caps that pin it. The cost of
    # list j is a sum of m_j sizes, so it lives on lo_j + d_j*Z with d_j the gcd of
    # the DIFFERENCES between the sizes the list can hold: sizes {1,3} have gcd 1
    # and yet reach only the costs of the parity of m_j. A cap between two
    # attainable costs is the same cap as the attainable cost below it. A cap AT
    # the least cost (or, resolved exactly, at the greatest) leaves the saddle at
    # infinity, but fixes the list by hand: it must hold every item cheaper than
    # its m_j-th cheapest size s, and fills up from the items of size s alone. The
    # items so fixed leave the problem with their weight, and the list keeps a
    # single size, hence no cost coordinate. Fixing items changes what the other
    # lists can reach, so the pass repeats until nothing moves.
    aidx = np.flatnonzero(alive)    # original index of each item still in the problem
    lidx = np.flatnonzero(live)     # original index of each list still in the problem
    fix = np.full(n, -1)            # fix[i] = j: every admissible state holds item i in list j
    pin = np.zeros(hk, dtype=bool)  # lists capped at an extreme of their cost
    logfix = 0.0
    dl = np.zeros(hk)               # span of the cost lattice of list j (0: a single size)
    hi = np.zeros(hk)               # dearest load list j can hold
    changed = True
    while changed:
        changed = False
        for j in range(hk):
            mj = int(mk[j])
            if mj == 0:
                continue
            idx = np.flatnonzero((G[:, j] > 0) & (fix < 0))
            if idx.size < mj:
                out.method = 'boundary'
                return 0.0, -np.inf, out
            srt = np.sort(sg[idx])
            lo = srt[:mj].sum()
            top = srt[srt.size - mj:].sum()
            if lo > kk[j]:
                out.method = 'boundary'
                return 0.0, -np.inf, out
            if costmode == 'exact' and top < kk[j]:
                out.method = 'boundary'
                return 0.0, -np.inf, out
            dj = 0
            for sz in srt:
                dj = gcd(dj, int(sz - srt[0]))
            dl[j] = dj
            hi[j] = top
            pinned = False
            if dj > 0:              # a single size leaves no cost to resolve: m_j times it
                off = np.mod(kk[j] - lo, dj)
                if off != 0:
                    if costmode == 'exact':
                        out.span = unit * dj
                        out.method = 'lattice'      # unreachable off the sublattice
                        return 0.0, -np.inf, out
                    kk[j] -= off
                if kk[j] == lo:
                    size = srt[mj - 1]
                    must = idx[sg[idx] < size]
                    pinned = True
                elif costmode == 'exact' and kk[j] == top:
                    size = srt[srt.size - mj]
                    must = idx[sg[idx] > size]
                    pinned = True
            if not pinned:
                if idx.size == mj:
                    # as many items within reach as slots: the list holds them
                    # all, whatever its cap
                    logfix += float(np.sum(np.log(G[idx, j])))
                    fix[idx] = j
                    mk[j] = 0
                    changed = True
                continue
            same = idx[sg[idx] == size]
            if same.size == mj - must.size:
                must = np.concatenate([must, same])     # the list is fully determined
            logfix += float(np.sum(np.log(G[must, j])))
            fix[must] = j
            G[sg != size, j] = 0.0
            mk[j] -= must.size
            kk[j] -= sg[must].sum()
            pin[j] = True
            changed = True
    fixitem = aidx[fix >= 0]
    fixlist = lidx[fix[fix >= 0]]
    pinlist = lidx[pin]
    cols = mk > 0
    # a pinning cap confines its list to one size, which can leave an item with no
    # list to go to: such an item drops out like one that could never be cached
    rows = (fix < 0) & np.any(G[:, cols] > 0, axis=1)
    G = G[np.ix_(rows, cols)]
    sg = sg[rows]
    aidx = aidx[rows]
    lidx = lidx[cols]
    mk, kk, dl, hi = mk[cols], kk[cols], dl[cols], hi[cols]
    n = int(G.shape[0])
    hk = int(mk.size)
    free = dl > 0                   # lists whose cost is not fixed by their occupancy
    lat = 0
    for j in range(hk):
        lat = gcd(lat, int(dl[j]))
    out.span = unit * max(lat, 1)
    if hk == 0:
        # every list is fully determined: the constant is the weight of that one state
        logE = float(logfix + gammaln(m + 1.0).sum())
        pij = np.zeros((n0, h0 + 1))
        pij[fixitem, 1 + fixlist] = 1.0
        pij[:, 0] = 1.0 - pij[:, 1:].sum(axis=1)
        out.pij = pij
        out.K = sigma @ pij[:, 1:]
        out.zeta[pinlist] = 0.0
        out.binding[pinlist] = True
        out.phi = logfix
        out.relerrEst = 0.0
        out.method = 'boundary'
        with np.errstate(over='ignore'):
            return float(np.exp(logE)), logE, out
    # the boundaries of the reduced problem are those of the original one
    if mk.sum() > n:
        out.method = 'boundary'
        return 0.0, -np.inf, out
    if mk.sum() == n:
        raise ValueError("cache_spm_size: the expansion requires sum(m) < n; at sum(m) = n the "
                         "saddle point escapes to infinity. Here the cost caps leave the lists "
                         "exactly as many items as they hold. Use cache_erec for a full cache.")
    # the lists share the items, so the caps can be met one by one and not together
    kmin = kk if costmode == 'exact' else np.full(hk, -np.inf)
    joint = _joint(G, sg, mk, kk, kmin, dl)
    if joint == 1:
        out.method = 'boundary'
        return 0.0, -np.inf, out
    if joint == 2:
        raise ValueError("cache_spm_size: the cost caps are tight jointly across the lists; "
                         "some lists can only be filled by holding between them every item of "
                         "the sizes they share, so that part of the cache is full and the "
                         "saddle point escapes to infinity. Use cache_erec, which is exact.")
    # a single item size makes the cost of list j equal to sigma*m_j identically,
    # so the cap carries no information and the 2h saddle is singular (rank h)
    if np.all(sg == sg[0]):
        cost = sg[0] * mk
        feasible = np.all(cost == kk) if costmode == 'exact' else np.all(cost <= kk)
        if not feasible:
            out.method = 'uniform-size'
            return 0.0, -np.inf, out
        capped = False              # fall through to the size-free expansion
        # 'uniform-size' says that the items GIVEN share one size; a pinning cap
        # that leaves a single size is still the size-tilted problem
        out.method = 'spm-size' if pin.any() else 'uniform-size'

    # --- saddle point ---
    if capped:
        th, et, bind, it, P, D = _saddle_cost(G, mk, sg, kk, costmode == 'atmost', free)
        ix = np.flatnonzero(bind)
        dof = hk + int(ix.size)
        phi = float(np.sum(np.log(D)) - mk @ th - kk[ix] @ et[ix])
        logdet = _logdet(_hessian(P, sg, ix))
        logH = phi - 0.5 * dof * np.log(2 * np.pi) - 0.5 * logdet
        logH += float(np.sum(np.log(dl[ix])))       # one attainable cost every d_j units
        if costmode == 'atmost':
            # resummation of the attainable costs below the cap, ratio zeta_j^{d_j}
            logH -= float(np.sum(np.log(-np.expm1(dl[ix] * et[ix]))))
            logH += _uniform(G, mk, sg, kk, dl, hi, free, et, bind, P, phi, logdet)
        if not out.method:
            out.method = 'spm-size'
    else:
        th, it, P, D = _saddle(G, mk)
        et = np.zeros(hk)
        bind = np.zeros(hk, dtype=bool)
        phi = float(np.sum(np.log(D)) - mk @ th)
        logdet = _logdet(_hessian(P, np.zeros(n), np.empty(0, dtype=int)))
        logH = phi - 0.5 * hk * np.log(2 * np.pi) - 0.5 * logdet
        if not out.method:
            out.method = 'spm'

    logH += logfix                                  # weight of the items fixed by a pinning cap
    logE = float(logH + gammaln(m + 1.0).sum())     # back to the cache_erec normalization
    with np.errstate(over='ignore'):
        E = float(np.exp(logE))

    # --- ray quantities, reported on the original item and list indexing ---
    out.xi[lidx] = np.exp(th)
    out.zeta[lidx] = np.exp(et / unit)
    out.binding[lidx] = bind
    out.zeta[pinlist] = 0.0         # a pinning cap is the limit zeta_j -> 0
    out.binding[pinlist] = True
    pij = np.zeros((n0, h0 + 1))
    pij[np.ix_(aidx, 1 + lidx)] = P
    pij[fixitem, 1 + fixlist] = 1.0
    pij[:, 0] = 1.0 - pij[:, 1:].sum(axis=1)
    out.pij = pij
    out.K = sigma @ pij[:, 1:]
    out.phi = phi + logfix
    out.logdetSigma = float(logdet)
    out.iter = int(it)
    out.relerrEst = float(0.14 * (1.0 / mk.min() + 1.0 / (n - mk.sum())))
    if min(mk.min(), n - mk.sum()) < 2:
        warnings.warn("cache_spm_size: the smallest occupancy is %d, so the expansion is only "
                      "qualitative here (estimated relative error %.0f%%); cache_erec is exact."
                      % (int(min(mk.min(), n - mk.sum())), 100 * out.relerrEst), RuntimeWarning)
    return E, logE, out


def _joint(G, sg, mk, kmax, kmin, dl):
    """Whether the costs can be met TOGETHER by lists that share the items.

    List j is to hold ``mk[j]`` items at a cost between ``kmin[j]`` and
    ``kmax[j]`` (equal when the cost is resolved exactly, infinite where there is
    no bound). Each list passes its own test on entry, against the items within
    its reach. That is not enough once two lists draw on the same items. A list
    confined to one size (``dl == 0``: pinned by its cap, or holding a single
    size from the start) claims ``mk`` items of that size; the claims on a size
    cannot exceed its items, and exhaust them only if those lists are a full
    cache of their own. What the claims leave is shared by the lists whose cost
    varies, and a set ``S`` of those needs ``sum_S mk`` items costing at most
    ``sum_S kmax``. The least such cost is that of the cheapest items left, a
    convex function of their number, so over all the sets ``S`` the slack
    ``sum_S kmax`` minus that cost is least on a set of the form
    ``{j: kmax_j/mk_j < s}``: the lists are taken in order of cap per slot and
    only the leading sets are examined. The lower bounds are tested the same way
    from above, with the dearest items and the lists in decreasing order of
    ``kmin_j/mk_j``.

    Returns 0 when the saddle point is finite, 1 when no state is admissible,
    and 2 when the caps are met only with some items held in every admissible
    state by lists that share them: a full cache within the cache, whose saddle
    point is at infinity. The test is exact when every list can hold every item
    of the sizes it is not excluded from by its cap; where ``gamma`` has other
    zeros the items within reach of the set are counted instead, which keeps
    both verdicts right but can miss a case.
    """
    n = G.shape[0]
    reach = G > 0
    sizes, cls = np.unique(sg, return_inverse=True)
    nc = sizes.size
    tight = False
    # claims of the lists confined to one size
    claim = np.zeros(nc)
    held = np.zeros(n, dtype=bool)          # items within reach of a confined list
    for j in np.flatnonzero(dl == 0):
        claim[cls[np.argmax(reach[:, j])]] += mk[j]
        held |= reach[:, j]
    room = np.bincount(cls[held], minlength=nc)
    if np.any(claim > room):
        return 1
    if np.any((claim == room) & (claim > 0)):
        tight = True
    # the lists whose cost varies, in order of cap per slot
    for dearest in (False, True):
        kk = kmin if dearest else kmax
        seq = np.flatnonzero((dl > 0) & np.isfinite(kk))
        ratio = kk[seq] / mk[seq]
        seq = seq[np.argsort(-ratio if dearest else ratio, kind='stable')]
        within = np.zeros(n, dtype=bool)    # items within reach of the leading lists
        need = 0.0
        cap = 0.0
        for j in seq:
            within |= reach[:, j]
            need += mk[j]
            cap += kk[j]
            avail = np.minimum(np.bincount(cls[within], minlength=nc),
                               np.bincount(cls[within | held], minlength=nc) - claim)
            if dearest:
                avail = avail[::-1]
                size = sizes[::-1]
            else:
                size = sizes
            before = np.concatenate([[0.0], np.cumsum(avail)[:-1]])
            if before[-1] + avail[-1] < need:
                return 1
            if before[-1] + avail[-1] == need:
                tight = True
            cost = float(size @ np.clip(need - before, 0.0, avail))
            if (cost < cap) if dearest else (cost > cap):
                return 1
            if cost == cap:
                tight = True
    return 2 if tight else 0


def _occupancy(G, sg, th, et):
    """pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i, D_i = 1 + sum_j (that numerator)."""
    A = G * np.exp(th[None, :] + np.outer(sg, et))
    D = 1.0 + A.sum(axis=1)
    return A / D[:, None], D


def _theta0(G, tgt):
    n = G.shape[0]
    slack = max(1.0 - tgt.sum() / n, 1e-9)
    return np.log(np.maximum(tgt, 1e-12) / np.maximum(G.sum(axis=0) * slack, 1e-12))


def _obj(G, sg, th, et, tgtm, tgtk, bind):
    _, D = _occupancy(G, sg, th, et)
    return float(np.sum(np.log(D)) - tgtm @ th - tgtk[bind] @ et[bind])


def _hessian(P, sg, ix):
    """grad^2 Psi in (theta, eta), restricted to the free eta coordinates ix.

    Each block is sum_i w_i Q^i with Q^i = diag(pi_i) - pi_i pi_i' and
    w = 1, sigma, sigma^2.
    """
    def qw(w):
        return np.diag((w[:, None] * P).sum(axis=0)) - P.T @ (w[:, None] * P)

    htt = qw(np.ones(P.shape[0]))
    if ix.size == 0:
        return htt
    hte = qw(np.asarray(sg, dtype=float))
    hee = qw(np.asarray(sg, dtype=float) ** 2)
    return np.block([[htt, hte[:, ix]], [hte[ix, :], hee[np.ix_(ix, ix)]]])


def _newton_step(H, g):
    try:
        d = -np.linalg.solve(H, g)
    except np.linalg.LinAlgError:
        # LAPACK refuses an exactly singular Hessian where the other codebases get a
        # step that is not finite: the outcome has to be the same error
        d = np.full(np.shape(g), np.nan)
    if not np.all(np.isfinite(d)):
        raise LineNumericalValueError("cache_spm_size: the saddle-point Newton step is not finite. With item "
                         "sizes this is the rank-h degeneracy of the size-tilted Hessian: the "
                         "sizes must genuinely vary for the cost coordinate to carry information.", error_id='LINE:numerical:Singular')
    return d


def _damp(d):
    step = 1.0
    while np.max(np.abs(step * d)) > 2.0:   # keep the tilts within a factor e^2 per iteration
        step /= 2.0
    return step


def _logdet(H):
    try:
        L = np.linalg.cholesky(0.5 * (H + H.T))
    except np.linalg.LinAlgError:
        raise LineNumericalValueError("cache_spm_size: the saddle-point Hessian is not positive definite; "
                         "the ray map is singular here. With item sizes this happens when the "
                         "sizes do not vary over the items the cache can hold, in which case the "
                         "cost cap carries no information.", error_id='LINE:numerical:Singular')
    return 2.0 * float(np.sum(np.log(np.diag(L))))


def _saddle(G, tgt):
    """Size-free saddle: Newton on theta = log xi for sum_i gamma_ij xi_j / D_i = m_j."""
    n, h = G.shape
    th = _theta0(G, tgt)
    zeros_n = np.zeros(n)
    zeros_h = np.zeros(h)
    noix = np.empty(0, dtype=int)
    it = 0
    for it in range(1, 201):
        P, D = _occupancy(G, zeros_n, th, zeros_h)
        g = P.sum(axis=0) - tgt
        if np.max(np.abs(g)) <= 1e-12 * max(1.0, float(np.max(np.abs(tgt)))):
            break
        d = _newton_step(_hessian(P, zeros_n, noix), g)
        th = th + _damp(d) * d
    P, D = _occupancy(G, zeros_n, th, zeros_h)
    return th, it, P, D


def _saddle_cost(G, tgtm, sg, tgtk, cumulative, free):
    """Cost-constrained saddle.

    Minimises the convex dual f(theta,eta) = sum_i log D_i - m.theta - k.eta over
    eta <= 0 when the caps are cumulative, so that complementary slackness selects
    the binding lists; over all of R^{2h} when the cost is resolved exactly. Only
    the lists in ``free`` carry a cost coordinate: eta_j stays 0 on the others.
    """
    n, h = G.shape
    th = _theta0(G, tgtm)
    et = np.zeros(h)
    bind = free.copy()
    tol = 1e-12 * max(1.0, float(np.max(np.abs(tgtm))), float(np.max(np.abs(tgtk))))
    it = 0
    for it in range(1, 201):
        P, D = _occupancy(G, sg, th, et)
        gth = P.sum(axis=0) - tgtm
        get = sg @ P - tgtk
        if cumulative:
            # at eta_j = 0 the cap binds when the mean cost exceeds it
            bind = free & ((et < 0) | (get > 0))
        ix = np.flatnonzero(bind)
        g = np.concatenate([gth, get[ix]])
        if np.max(np.abs(g)) <= tol:
            break
        d = _newton_step(_hessian(P, sg, ix), g)
        step = _damp(d)
        fcur = _obj(G, sg, th, et, tgtm, tgtk, bind)
        # Backtrack until the dual decreases. The slack is essential, not cosmetic:
        # Newton reaches the floating-point floor of f in a handful of steps, and a
        # strict test then rejects every step and halves to zero without converging.
        ftol = 1e-12 * (1.0 + abs(fcur))
        for _ in range(40):
            thn = th + step * d[:h]
            etn = et.copy()
            etn[ix] = et[ix] + step * d[h:]
            if cumulative:
                etn = np.minimum(etn, 0.0)
            if _obj(G, sg, thn, etn, tgtm, tgtk, bind) <= fcur + ftol:
                break
            step /= 2.0
        moved = max(float(np.max(np.abs(thn - th))), float(np.max(np.abs(etn - et))))
        th, et = thn, etn
        if moved <= 1e-13:          # the iterate can no longer move: at the floor
            break
    P, D = _occupancy(G, sg, th, et)
    if cumulative:
        bind = et < 0
    return th, et, bind, it, P, D


# Below this |w| the two saddles of the uniform correction nearly coincide and
# 1/u - 1/w is a difference of two large numbers; it is then taken from the same
# formula at the cap moved two such widths either way, where it is smooth.
_WTIE = 0.02
# A slack cap further than this many standard deviations above the mean cost
# leaves a tail below 1e-15, so the list contributes a factor 1.
_ZFAR = 8.0


def _uniform(G, tgtm, sg, tgtk, dl, hi, free, et, bind, P, phi, logdet):
    """Log of the uniform correction to the cumulative amplitude.

    The plain expansion treats a list as either binding (the costs below the cap
    resummed geometrically, a factor 1/(1-zeta_j^{d_j})) or slack (a factor 1).
    Neither holds when the cap sits within a few standard deviations of the mean
    cost: the factor blows up from the binding side and misses a probability near
    1/2 from the slack side. With every other binding cost held at its cap, the
    sum over the costs of list j below k_j is a conditional tail probability, and
    its saddle-point form valid through the transition (Lugannani-Rice in the
    lattice form of Daniels, conditional form of Skovgaard) is

        P_j = Phi(-w) + phi(w) (1/u - 1/w),
        w = sgn(-eta_j) sqrt(2 (f0 - f1)),
        u = (1 - zeta_j^{d_j}) / d_j * sqrt(det H1 / det H0),

    where f1, H1, eta_j belong to the saddle resolving the cost of list j at k_j
    and f0, H0 to the one that leaves it free. Far on the binding side
    P_j -> phi(w)/u, which is the geometric factor already applied, so the
    correction there is P_j u / phi(w) = 1 + u (Phi(-w)/phi(w) - 1/w); on the slack
    side it is P_j itself. The lists are corrected one at a time.
    """
    corr = 0.0
    for j in np.flatnonzero(free):
        with_j = bind.copy()
        with_j[j] = True
        if bind[j]:
            without = bind.copy()
            without[j] = False
            f0, ld0, _, ok = _saddle_exact(G, tgtm, sg, tgtk, without)
            f1, ld1, ej = phi, logdet, et[j]
        else:
            if tgtk[j] >= hi[j]:
                continue            # every load the list can hold fits under the cap
            f0, ld0 = phi, logdet
            # Gaussian screen: conditional variance of the cost of list j, as the
            # Schur complement of its coordinate in the Hessian at this saddle
            var = np.exp(_logdet(_hessian(P, sg, np.flatnonzero(with_j))) - logdet)
            if tgtk[j] - sg @ P[:, j] > _ZFAR * np.sqrt(var):
                continue
            if _joint(G, sg, tgtm, *_resolved(tgtk, with_j), dl) != 0:
                continue            # jointly with the binding lists, likewise
            f1, ld1, etj, ok = _saddle_exact(G, tgtm, sg, tgtk, with_j)
            ej = etj[j]
        if not ok:
            continue
        a, ua = _tail_scales(f0, f1, ld0, ld1, ej, dl[j])
        if a >= _WTIE:
            if bind[j]:
                val = 1.0 + ua * _mills_excess(a)
            else:
                val = 1.0 - _npdf(a) * (_mills_excess(a) + 1.0 / ua)
        else:
            dk = 2.0 * _WTIE * np.exp(0.5 * (ld1 - ld0))
            lam = 0.0
            for sgn in (1.0, -1.0):
                kn = np.array(tgtk, dtype=float)
                kn[j] += sgn * dk
                if _joint(G, sg, tgtm, *_resolved(kn, with_j), dl) != 0:
                    ok = False      # the displaced cost is not attainable
                    break
                f1n, ld1n, etn, okn = _saddle_exact(G, tgtm, sg, kn, with_j)
                an, uan = _tail_scales(f0, f1n, ld0, ld1n, etn[j], dl[j])
                ok = ok and okn and an > 0.0
                if ok:
                    lam += 0.5 * (1.0 / uan - 1.0 / an) * (1.0 if etn[j] < 0 else -1.0)
            if not ok:
                continue
            if bind[j]:
                val = ua * (_mills(a) + lam)
            else:
                val = 1.0 - _npdf(a) * (_mills(a) - lam)
        # the saddle-point tail formula is not confined to (0,1] on very small
        # problems; outside it the uniform term is dropped for this list
        if np.isfinite(val) and val > 0.0 and (bind[j] or val <= 1.0):
            corr += float(np.log(val))
    return corr


def _resolved(tgtk, coords):
    """Cost bounds of the saddle resolving the cost exactly on ``coords`` only."""
    k = np.asarray(tgtk, dtype=float)
    return np.where(coords, k, np.inf), np.where(coords, k, -np.inf)


def _saddle_exact(G, tgtm, sg, tgtk, coords):
    """Saddle resolving the cost exactly on the lists ``coords``, free elsewhere.

    Returns the dual value, the log-determinant of its Hessian, eta, and whether
    the Newton iteration met the saddle conditions.
    """
    th, et, _, _, P, D = _saddle_cost(G, tgtm, sg, tgtk, False, coords)
    ix = np.flatnonzero(coords)
    f = float(np.sum(np.log(D)) - tgtm @ th - tgtk[ix] @ et[ix])
    res = np.concatenate([P.sum(axis=0) - tgtm, (sg @ P - tgtk)[ix]])
    scale = max(1.0, float(np.max(np.abs(tgtm))), float(np.max(np.abs(tgtk))))
    ok = bool(np.max(np.abs(res)) <= 1e-8 * scale)
    return f, _logdet(_hessian(P, sg, ix)), et, ok


def _tail_scales(f0, f1, ld0, ld1, ej, dj):
    """|w| and |u| of the tail formula; both carry the sign of -eta_j."""
    a = float(np.sqrt(max(2.0 * (f0 - f1), 0.0)))
    ua = float(abs(np.expm1(dj * ej)) / dj * np.exp(0.5 * (ld1 - ld0)))
    return a, ua


def _npdf(a):
    return float(np.exp(-0.5 * a * a) / np.sqrt(2.0 * np.pi))


def _mills(a):
    """Mills ratio Phi(-a)/phi(a) for a >= 0."""
    if a > 25.0:
        return _mills_excess(a) + 1.0 / a
    return float(0.5 * erfc(a / np.sqrt(2.0)) / _npdf(a))


def _mills_excess(a):
    """Phi(-a)/phi(a) - 1/a for a > 0, by its asymptotic series once a is large."""
    if a > 25.0:
        a2 = a * a
        return (-1.0 + (3.0 - 15.0 / a2) / a2) / (a2 * a)
    return _mills(a) - 1.0 / a
