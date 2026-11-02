"""Majumdar-Woodside robust box bounds on an LQN.

Port of ``matlab/src/api/lqn/lqn_boxbounds.m``. Every reference task is one
closed class of a product-form-shaped network whose stations are the hosts;
the demand of a reference class at a host is the host demand of the activities
its entries reach through synchronous calls, weighted by the mean call counts,
and the visit count of every element is accumulated the same way. The
per-class throughput bounds come from :func:`pfqn_mwrbb` and are mapped back
onto element throughputs and host utilizations.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from typing import Dict, List

import numpy as np

from ...constants import CallType, SchedStrategy


def _flat(x):
    return np.asarray(x).ravel()


def _parent(lqn, idx: int) -> int:
    p = _flat(lqn.parent)
    return int(p[idx]) if idx < len(p) else -1


def _isref(lqn, tidx: int) -> bool:
    f = getattr(lqn, 'isref', None)
    if f is None:
        return False
    if isinstance(f, dict):
        return bool(f.get(tidx, False))
    f = _flat(f)
    return tidx < len(f) and bool(f[tidx])


def _mult(lqn, idx: int) -> float:
    m = lqn.mult
    if isinstance(m, dict):
        return float(m.get(idx, 1.0))
    m = _flat(m)
    return float(m[idx]) if idx < len(m) else 1.0


def _mean_of(value) -> float:
    """Mean of a struct entry holding a Distribution, a scalar or None."""
    if value is None:
        return float('nan')
    if isinstance(value, (int, float, np.integer, np.floating)):
        return float(value)
    for attr in ('getMean', 'get_mean'):
        if hasattr(value, attr):
            return float(getattr(value, attr)())
    if hasattr(value, 'mean'):
        v = value.mean
        return float(v() if callable(v) else v)
    return float('nan')


def _field_mean(lqn, mean_name: str, base_name: str, idx: int) -> float:
    """``lqn.<mean_name>(idx)`` when the struct carries it, else the mean of
    ``lqn.<base_name>{idx}``; NaN when neither is defined."""
    mv = getattr(lqn, mean_name, None)
    if mv is not None and not isinstance(mv, dict) and np.size(mv) > idx:
        return float(_flat(mv)[idx])
    base = getattr(lqn, base_name, None)
    if base is None:
        return float('nan')
    if isinstance(base, dict):
        return _mean_of(base.get(idx, None))
    if idx < len(base):
        return _mean_of(base[idx])
    return float('nan')


def _call_mean(lqn, cidx: int) -> float:
    m = _field_mean(lqn, 'callproc_mean', 'callproc', cidx)
    if not np.isfinite(m):
        cp = np.asarray(lqn.callpair)
        if cp.ndim == 2 and cp.shape[0] > cidx and cp.shape[1] > 2:
            m = float(cp[cidx, 2])
    return m if np.isfinite(m) else 1.0


def _members(container, key: int) -> List[int]:
    if container is None:
        return []
    if isinstance(container, dict):
        v = container.get(key, [])
    else:
        v = container[key] if key < len(container) else []
    if v is None:
        return []
    return [int(x) for x in _flat(v)]


def _sched(lqn, idx: int):
    s = lqn.sched
    v = s.get(idx, None) if isinstance(s, dict) else (_flat(s)[idx] if idx < np.size(s) else None)
    if v is None:
        return None
    if isinstance(v, SchedStrategy):
        return v
    try:
        return SchedStrategy(int(v))
    except (TypeError, ValueError):
        return v


def _disc_code(s) -> int:
    """0=FCFS, 1=processor sharing, 2=non-preemptive priority, 3=preemptive
    priority, 4=anything else (discipline-independent lower bound)."""
    name = s.name if hasattr(s, 'name') else str(s)
    if name == 'FCFS':
        return 0
    if name in ('PS', 'DPS', 'GPS', 'PSPRIO', 'DPSPRIO', 'GPSPRIO'):
        return 1
    if name == 'HOL':
        return 2
    if name in ('FCFSPRPRIO', 'LCFSPRPRIO'):
        return 3
    return 4


def _visit_entry(lqn, eidx: int, mult: float, nH: int, d: np.ndarray, vis: np.ndarray) -> None:
    vis[eidx] += mult
    tidx = _parent(lqn, eidx)           # task hosting this entry
    if 0 <= tidx < vis.size:
        vis[tidx] += mult
    for aidx in _members(lqn.actsof, eidx):
        if _parent(lqn, aidx) == _parent(lqn, eidx):   # activity of this entry
            _visit_activity(lqn, aidx, mult, nH, d, vis)


def _visit_activity(lqn, aidx: int, mult: float, nH: int, d: np.ndarray, vis: np.ndarray) -> None:
    vis[aidx] += mult
    tidx = _parent(lqn, aidx)
    hidx = _parent(lqn, tidx) if tidx >= 0 else -1        # host absolute index
    hd = _field_mean(lqn, 'hostdem_mean', 'hostdem', aidx)
    if not np.isfinite(hd):
        hd = 0.0
    hrow = hidx - int(getattr(lqn, 'hshift', 0))
    if 0 <= hrow < nH:
        d[hrow] += mult * hd
    for cidx in _members(lqn.callsof, aidx):
        ctype = _flat(lqn.calltype)[cidx] if not isinstance(lqn.calltype, dict) else lqn.calltype.get(cidx)
        if int(ctype) == int(CallType.SYNC):
            cmean = _call_mean(lqn, cidx)
            callee = int(np.asarray(lqn.callpair)[cidx, 1])
            _visit_entry(lqn, callee, mult * cmean, nH, d, vis)


def lqn_boxbounds(lqn) -> Dict[str, np.ndarray]:
    """
    Robust box bounds on the throughputs and host utilizations of an LQN.

    Args:
        lqn: LayeredNetworkStruct (0-based indices, as built by
            LayeredNetwork.getStruct)

    Returns:
        dict with
            refidx: indices of the reference tasks, one class each
            Xlo, Xup: per-class throughput bounds from pfqn_mwrbb
            TN_lo, TN_up: (nidx,) element throughput bounds, NaN where the
                element is not visited
            UN_lo, UN_up: (nidx,) host utilization bounds on the host rows
                (NaN elsewhere)
            D: (nhosts x R) per-class host demands

    References:
        MATLAB: matlab/src/api/lqn/lqn_boxbounds.m
    """
    from ..pfqn.bounds import pfqn_mwrbb

    nidx = int(lqn.nidx)
    nH = int(lqn.nhosts)
    hshift = int(getattr(lqn, 'hshift', 0))

    refidx = [int(lqn.tshift) + t for t in range(int(lqn.ntasks))
              if _isref(lqn, int(lqn.tshift) + t)]
    R = len(refidx)

    D = np.zeros((nH, R))
    Vis = np.zeros((nidx, R))
    Nref = np.zeros(R)
    Zref = np.zeros(R)
    for r, tidx in enumerate(refidx):
        n = _mult(lqn, tidx)
        Nref[r] = 1.0 if np.isinf(n) else n     # open/infinite ref treated as 1
        z = _field_mean(lqn, 'think_mean', 'think', tidx)
        Zref[r] = 0.0 if not np.isfinite(z) else z
        for eidx in _members(lqn.entriesof, tidx):
            _visit_entry(lqn, eidx, 1.0, nH, D[:, r], Vis[:, r])

    schedH = np.zeros(nH)
    for h in range(nH):
        schedH[h] = _disc_code(_sched(lqn, hshift + h))
    prio = np.zeros(R)

    V = (D > 0).astype(float)
    # pfqn_mwrbb bounds SINGLE-server stations and a processor may have c
    # cores. A c-core processor is never faster than one server c times as
    # fast, nor slower than one server at the per-core speed: the upper bound is
    # taken on D/c and the lower on D (lqn_boxbounds.m). Feeding D to both read
    # every processor as one core, and gallery_lqn_basic's 2-core P1 capped T1
    # at 6.67, half the true 13.3, under the name of an upper bound.
    multH = np.ones(nH)
    for h in range(nH):
        c = _mult(lqn, hshift + h)
        if np.isfinite(c) and c >= 1:
            multH[h] = c
    Xup = np.asarray(pfqn_mwrbb(V, D / multH[:, None], Nref, Zref, schedH, prio)[1], dtype=float).ravel()
    Xlo = np.asarray(pfqn_mwrbb(V, D, Nref, Zref, schedH, prio)[0], dtype=float).ravel()

    TN_lo = np.full(nidx, np.nan)
    TN_up = np.full(nidx, np.nan)
    UN_lo = np.full(nidx, np.nan)
    UN_up = np.full(nidx, np.nan)
    for idx in range(nidx):
        if np.any(Vis[idx, :] > 0):
            TN_lo[idx] = float(np.sum(Xlo * Vis[idx, :]))
            TN_up[idx] = float(np.sum(Xup * Vis[idx, :]))
    for h in range(nH):
        # utilization is the busy fraction of the cores, X*D/c
        UN_lo[hshift + h] = float(np.sum(Xlo * D[h, :])) / multH[h]
        UN_up[hshift + h] = float(np.sum(Xup * D[h, :])) / multH[h]

    return {'refidx': np.asarray(refidx, dtype=int), 'Xlo': Xlo, 'Xup': Xup,
            'TN_lo': TN_lo, 'TN_up': TN_up, 'UN_lo': UN_lo, 'UN_up': UN_up, 'D': D}
