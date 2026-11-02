"""Decomposition-aggregation driver for integrated cache-queueing networks.

Native-Python port of matlab/src/api/da/da_cacheqn.m, da_cache_isolate.m and
da_cacheqn_itemprob.m. Each Cache node is relabelled as a ClassSwitch whose
read -> hit / miss routing probabilities are the hit/miss probabilities of the
isolated cache under the current per-class read rates lambda; the network
solve (netfun) then returns the throughputs from which the read rates at the
cache are recomputed, and da_fpi iterates to the fixed point in the 1-norm.
"""
import numpy as np

from ..sn import NodeType
from ..cache.rrm import cache_gamma_lp
from ..mc.dtmc import dtmc_stochcomp
from ..sn.transforms import sn_refresh_visits
from .fpi import da_fpi

__all__ = ['da_cacheqn', 'da_cache_isolate', 'da_cacheqn_itemprob']


def _is_cache(nt):
    return nt == NodeType.CACHE or int(nt) == int(NodeType.CACHE)


def _class_vec(v):
    """Per-class index vector (0-based, -1 where absent) from a nodeparam field."""
    return np.atleast_1d(np.asarray(v)).astype(int).ravel()


def _cache_routing_costs(ch, u, n, h):
    """Rcost as the nested list R[v][k] of (h+1)x(h+1) matrices cache_gamma_lp reads.

    MATLAB: Rcost = ch.accost; when empty, the default shift-on-miss chain
    diag(ones(1,h),1) with R(h+1,h+1)=1 for every (v,k).
    """
    R_cost = getattr(ch, 'accost', None)
    if R_cost is None or (isinstance(R_cost, np.ndarray) and R_cost.size == 0) \
            or (isinstance(R_cost, (list, tuple)) and len(R_cost) == 0):
        R = [[None for _ in range(n)] for _ in range(u)]
        for v in range(u):
            for k in range(n):
                Rmat = np.diag(np.ones(h), 1)
                Rmat[h, h] = 1.0
                R[v][k] = Rmat
        return R
    R = [[None for _ in range(n)] for _ in range(u)]
    if isinstance(R_cost, (list, tuple)):
        for v in range(min(u, len(R_cost))):
            if R_cost[v] is None:
                continue
            if isinstance(R_cost[v], (list, tuple)):
                for k in range(min(n, len(R_cost[v]))):
                    if R_cost[v][k] is not None:
                        R[v][k] = np.asarray(R_cost[v][k], dtype=float)
            else:
                for k in range(n):
                    R[v][k] = np.asarray(R_cost[v], dtype=float)
    else:
        R_cost = np.asarray(R_cost, dtype=float)
        if R_cost.ndim == 4:
            for v in range(min(u, R_cost.shape[0])):
                for k in range(min(n, R_cost.shape[1])):
                    R[v][k] = R_cost[v, k]
        elif R_cost.ndim == 3:
            for v in range(u):
                for k in range(min(n, R_cost.shape[0])):
                    R[v][k] = R_cost[k]
        else:
            for v in range(u):
                for k in range(n):
                    R[v][k] = R_cost.copy()
    for v in range(u):
        for k in range(n):
            if R[v][k] is None:
                Rmat = np.diag(np.ones(h), 1)
                Rmat[h, h] = 1.0
                R[v][k] = Rmat
    return R


def da_cache_isolate(ch, lam):
    """Isolated-cache inputs under the per-class read rates lam.

    Port of matlab/src/api/da/da_cache_isolate.m.

    Returns:
        (gamma, lambda_cache, Rcost): the access factors from cache_gamma_lp,
        the per-class per-item per-list read rates lambda_cache[v,k,l] =
        lam[v]*pread[v][k] (u x n x (h+1)) and the routing cost matrices.
    """
    m = np.atleast_1d(np.asarray(ch.itemcap)).ravel()
    n = int(ch.nitems)
    h = len(m)
    lam = np.asarray(lam, dtype=float).ravel()
    u = len(lam)
    lambda_cache = np.zeros((u, n, h + 1))

    pread = getattr(ch, 'pread', None)
    for v in range(u):
        pread_v = None
        if pread is not None:
            if isinstance(pread, dict):
                pread_v = pread.get(v)
            elif isinstance(pread, (list, tuple)):
                pread_v = pread[v] if v < len(pread) else None
            elif isinstance(pread, np.ndarray):
                pread_v = pread if pread.ndim == 1 else (pread[v, :] if v < pread.shape[0] else None)
        if pread_v is None:
            continue
        pread_v = np.atleast_1d(np.asarray(pread_v, dtype=float)).ravel()
        if np.any(np.isnan(pread_v)):
            continue  # MATLAB: ~isnan(ch.pread{v})
        for k in range(min(n, len(pread_v))):
            for l in range(h + 1):
                lambda_cache[v, k, l] = lam[v] * pread_v[k]

    Rcost = _cache_routing_costs(ch, u, n, h)
    gamma = np.asarray(cache_gamma_lp(lambda_cache, Rcost)[0], dtype=float)
    return gamma, lambda_cache, Rcost


def da_cacheqn(sn, missfun, netfun, options):
    """Run the cache-queueing decomposition-aggregation fixed point.

    Port of matlab/src/api/da/da_cacheqn.m.

    Args:
        sn: NetworkStruct of the model (mutated in place: Cache nodes become
            ClassSwitch nodes, rtnodes/rt/visits/nodevisits are rewritten).
        missfun: callable (gamma, m, lambda_cache, ch) -> per-class miss rates.
        netfun: callable (sn) -> result with .XN (the network solve).
        options: solver options (iter_max, iter_tol and, optionally, config
            with da_damping / da_nanstop / da_miniter).

    Returns:
        (res, hitprob, missprob, it, sn, cacheinfo): the last network result,
        the (ncaches x K) hit and miss probabilities, the number of sweeps, the
        rewritten sn and a dict with keys node, gamma, m, lambda_cache, Rcost,
        strat (one entry per cache) for da_cacheqn_itemprob.
    """
    I = int(sn.nnodes)
    K = int(sn.nclasses)

    statefulNodesClasses = []
    for ind in range(I):
        if sn.isstateful[ind] != 0:
            statefulNodesClasses.extend([ind * K + r for r in range(K)])
    statefulNodesClasses = np.asarray(statefulNodesClasses, dtype=int)

    caches = [i for i in range(I) if _is_cache(sn.nodetype[i])]
    ncaches = len(caches)

    # each cache is isolated against the read stream of the surrounding network, so a cache fed by another
    # cache's hit or miss stream (set_miss_cache) would be solved against the wrong arrivals
    rtn = np.asarray(sn.rtnodes, dtype=float)
    for ind in caches:
        outs = np.concatenate([_class_vec(sn.nodeparam[ind].hitclass), _class_vec(sn.nodeparam[ind].missclass)])
        outs = np.unique(outs[outs >= 0]).astype(int)
        for jnd in caches:
            if jnd != ind and outs.size and np.any(rtn[ind * K + outs, jnd * K:(jnd + 1) * K] > 0):
                from ..io.errors import LineUnsupportedError
                raise LineUnsupportedError(
                    f'The cache fixed point does not support a cache network in which cache {sn.nodenames[ind]} '
                    f'feeds cache {sn.nodenames[jnd]}; use CTMC, SSA or LDES.', error_id='LINE:unsupported:Cache')

    hitprob = np.zeros((ncaches, K))
    missprob = np.zeros((ncaches, K))
    res_holder = {'res': None}

    cacheinfo = {
        'node': list(caches),
        'gamma': [None] * ncaches,
        'm': [None] * ncaches,
        'lambda_cache': [None] * ncaches,
        'Rcost': [None] * ncaches,
        'strat': [None] * ncaches,
    }

    lambda0 = np.zeros(K)
    for cIdx, ind in enumerate(caches):
        ch = sn.nodeparam[ind]
        inputClass = np.where(_class_vec(ch.hitclass) >= 0)[0]
        # Constant seed, as MATLAB da_cacheqn: a draw from the global numpy
        # stream made the converged point depend on the process's RNG history (BUG-102)
        lambda0[inputClass] = 0.5
        sn.nodetype[ind] = NodeType.CLASSSWITCH

    def da_sweep(x, itnum):
        lam = np.array(x, dtype=float)
        for cIdx, ind in enumerate(caches):
            ch = sn.nodeparam[ind]
            hitClass = _class_vec(ch.hitclass)
            missClass = _class_vec(ch.missclass)
            inputClass = np.where(hitClass >= 0)[0]

            gamma, lambda_cache, Rcost = da_cache_isolate(ch, lam)
            cacheinfo['gamma'][cIdx] = gamma
            cacheinfo['m'][cIdx] = np.atleast_1d(np.asarray(ch.itemcap)).ravel()
            cacheinfo['lambda_cache'][cIdx] = lambda_cache
            cacheinfo['Rcost'][cIdx] = Rcost
            cacheinfo['strat'][cIdx] = getattr(ch, 'replacestrat', None)

            missrate = missfun(gamma, cacheinfo['m'][cIdx], lambda_cache, ch)
            missrate = np.asarray(missrate, dtype=float).ravel()
            with np.errstate(divide='ignore', invalid='ignore'):
                missprob[cIdx, :] = missrate / lam  # NaN if no arrivals
            hitprob[cIdx, :] = 1.0 - missprob[cIdx, :]
            hitprob[np.isnan(hitprob)] = 0.0
            missprob[np.isnan(missprob)] = 0.0

            for r in inputClass:
                sn.rtnodes[ind * K + r, :] = 0.0
                for jnd in range(I):
                    if sn.connmatrix[ind, jnd]:
                        sn.rtnodes[ind * K + r, jnd * K + hitClass[r]] = hitprob[cIdx, r]
                        sn.rtnodes[ind * K + r, jnd * K + missClass[r]] = missprob[cIdx, r]
            sn.rt = dtmc_stochcomp(sn.rtnodes, statefulNodesClasses)

        # sn_refresh_visits(sn, chains, rt, rtnodes): the Python refresh reads
        # rt_visits when present, so point it at the rebuilt routing
        sn.rt_visits = sn.rt
        sn_refresh_visits(sn)

        res = netfun(sn)
        res_holder['res'] = res

        nv = None
        for val in sn.nodevisits.values():
            if val is None:
                continue
            nv = np.asarray(val, dtype=float) if nv is None else nv + np.asarray(val, dtype=float)

        chains = np.asarray(sn.chains)
        XN = np.asarray(res.XN, dtype=float).ravel()
        refstat = np.asarray(sn.refstat).ravel()
        refclass = np.asarray(sn.refclass).ravel() if sn.refclass is not None else None
        for cIdx, ind in enumerate(caches):
            inputClass = np.where(_class_vec(sn.nodeparam[ind].hitclass) >= 0)[0]
            for r in inputClass:
                c = int(np.where(chains[:, r] != 0)[0][0])
                inchain = np.where(chains[c, :] != 0)[0]
                refnode = int(sn.stationToNode[int(refstat[r])])
                rc = int(refclass[c]) if refclass is not None else -1
                if rc > -1:
                    lam[r] = np.sum(XN[inchain]) * nv[ind, r] / nv[refnode, rc]
                else:
                    lam[r] = np.sum(XN[inchain]) * nv[ind, r] / nv[refnode, r]
        return lam, np.array(x, dtype=float)

    config = getattr(options, 'config', None)

    def _cfg(name, default):
        if config is None:
            return default
        if isinstance(config, dict):
            val = config.get(name, None)
        else:
            val = getattr(config, name, None)
        return default if val is None else val

    # SolverMVAOptions spells the iteration cap max_iter; every other options
    # object uses the canonical iter_max
    iter_max = getattr(options, 'iter_max', None)
    if iter_max is None:
        iter_max = getattr(options, 'max_iter')
    _, it, _ = da_fpi(da_sweep, lambda0, iter_max, options.iter_tol,
                      damping=_cfg('da_damping', 1.0),
                      norm=lambda a, b: float(np.sum(np.abs(np.asarray(a, dtype=float) - np.asarray(b, dtype=float)))),
                      nanstop=bool(_cfg('da_nanstop', False)),
                      miniter=int(_cfg('da_miniter', 1)))

    return res_holder['res'], hitprob, missprob, it, sn, cacheinfo


def da_cacheqn_itemprob(cacheinfo, ci):
    """Per-item occupancy [nitems x (lists+1)] of cache ci from the converged
    isolated-cache inputs of da_cacheqn.

    Port of matlab/src/api/da/da_cacheqn_itemprob.m: LRU uses the TTL
    approximation cache_ttl_lrua on the converged lambda_cache/Rcost; RR/FIFO
    use the exact recursion cache_prob_erec(gamma, m), skipped (NaN, with a
    warning) past 10 items. Returns None when the cache has no gamma (MATLAB []).
    """
    from ..cache import cache_prob_erec, cache_ttl_lrua
    from ..io.logging import line_warning
    from ...lang.base import ReplacementStrategy

    gamma = cacheinfo['gamma'][ci]
    if gamma is None or np.size(gamma) == 0:
        return None
    gamma = np.asarray(gamma, dtype=float)
    m = np.atleast_1d(np.asarray(cacheinfo['m'][ci])).ravel()
    ni = int(gamma.shape[0])
    hi = len(m)
    if cacheinfo['strat'][ci] == ReplacementStrategy.LRU:
        return cache_ttl_lrua(cacheinfo['lambda_cache'][ci], cacheinfo['Rcost'][ci], m)
    if ni > 10:
        line_warning('da_cacheqn_itemprob',
                     'Per-item cache occupancy (getAvgItemTable) requires the exact algorithm for RR/FIFO and is skipped for caches with more than 10 items (%d items); reporting NaN.' % ni)
        return np.full((ni, hi + 1), np.nan)
    return cache_prob_erec(gamma, m)
