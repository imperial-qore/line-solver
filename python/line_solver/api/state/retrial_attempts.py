"""Retrial with a finite number of attempts at a CTMC station.

``Queue.set_retrial(jobclass, delay, max_attempts)``: an arriving job that
finds every server busy joins the orbit with no attempts made; each retry that
finds every server busy counts one more, and a job that has failed
``max_attempts`` retries is lost (LDES, ``Solver_ssj.retrialActions``;
``max_attempts <= 0`` means unlimited and needs no block).

The orbit stays where the unlimited retrial keeps it (the class tokens of the
station's buffer); the station's local state ends with a block of
``max_attempts`` counters, ``n[a]`` = orbiting jobs that have failed ``a``
retries, which sum to the orbit size. Under the LINEAR policy every orbiting
job carries its own Exp(retrialMu) clock, so level ``a`` retries at rate
``n[a] * retrialMu``: a success takes one level-``a`` job into service, a
failure moves it to level ``a+1``, or loses it from the last level.

Served for an OPEN retrial class under the LINEAR policy, with persistent
customers and no orbital search: a lost closed job would empty its chain, the
CONSTANT policy retries the OLDEST job (an order the counters do not keep), and
the non-persistent and orbital-search rules would need their own attempt
semantics. Each of those is refused by name in ``solver_ctmc_state_supports``.
"""

import numpy as np

from ...constants import EventType


def attempts_info(sn, ind):
    """``{'ist', 'cls', 'M', 'mu'}`` of a finite-attempt retrial station, else None."""
    if not sn.isstation[ind]:
        return None
    ist = int(sn.nodeToStation[ind])
    rproc = getattr(sn, 'retrialProc', None)
    rmax = getattr(sn, 'retrialMaxAttempts', None)
    if rproc is None or rmax is None or ist >= len(rproc):
        return None
    rmax = np.atleast_2d(np.asarray(rmax, dtype=float))
    for r in range(int(sn.nclasses)):
        if rproc[ist][r] is not None and r < rmax.shape[1] and rmax[ist, r] > 0:
            return {'ist': ist, 'cls': r, 'M': int(rmax[ist, r]),
                    'mu': float(np.asarray(sn.retrialMu)[ist, r])}
    return None


def compositions(total, parts):
    """Every vector of ``parts`` nonnegative integers summing to ``total``."""
    if parts == 1:
        yield (total,)
        return
    for first in range(total, -1, -1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


def orbit_size(sn, ind, row, info):
    from .marginal import toMarginal
    _, nir, sir, _ = toMarginal(sn, ind, np.atleast_2d(row))
    return int(round(float(nir[0, info['cls']]) - float(sir[0, info['cls']])))


def ctmc_retrial_attempts(sn):
    """Record the finite-attempt retrial stations and widen their initial rows.

    Returns ``{node: info}``; an initial orbit is placed at level 0.
    """
    out = {}
    for ind in range(int(sn.nnodes)):
        info = attempts_info(sn, ind)
        if info is None:
            continue
        # Another controller on the station (breakdown status, true-BAS marker,
        # polling controller, setup block) reads the trailing local-state
        # column too, which this block occupies: refused, as in MATLAB
        # solver_ctmc_attempts (nvars(ind, 2R+1:end) ~= 0).
        from .ctmc_ssg import _is_breakdown_station, _is_bas_station
        R = int(sn.nclasses)
        nv = np.atleast_2d(np.asarray(sn.nvars)) if getattr(sn, 'nvars', None) is not None else None
        if (_is_breakdown_station(sn, ind) or _is_bas_station(sn, info['ist'])
                or (nv is not None and nv.shape[1] > 2 * R and np.any(nv[ind, 2 * R:] != 0))):
            from ..io.errors import LineUnsupportedError
            raise LineUnsupportedError(
                'SolverCTMC does not combine a finite maxAttempts with another station controller '
                'at %s. Use SolverLDES.' % sn.nodenames[ind], error_id='LINE:unsupported:Retrial')
        out[ind] = info
        isf = int(sn.nodeToStateful[ind])
        if sn.state is not None and isf < len(sn.state) and sn.state[isf] is not None:
            row = np.atleast_2d(np.asarray(sn.state[isf], dtype=float))
            o = orbit_size(sn, ind, row[0], info)
            blk = np.zeros((row.shape[0], info['M']))
            blk[:, 0] = o
            sn.state[isf] = np.hstack([row, blk])
    sn._attempts_info = out
    return out


def after_event_attempts(sn, ind, inspace, event, job_class, inner):
    """ARV and RETRY at a finite-attempt retrial station.

    ``inner(rows, event, cls)`` is the ordinary after_event on the full row
    (the block rides along as trailing local variables).
    """
    info = sn._attempts_info[ind]
    R = int(sn.nclasses)
    M = info['M']
    rows_out, rates, probs, starts = [], [], [], []

    def add(row, rate, prob, start):
        rows_out.append(np.asarray(row, dtype=float)); rates.append(rate); probs.append(prob)
        starts.append(np.zeros(R) if start is None else np.asarray(start, dtype=float).ravel())

    for row in np.atleast_2d(inspace):
        row = np.asarray(row, dtype=float)
        n = len(row)
        if event == EventType.ARV:
            o, rt, pr, st, _ = inner(np.atleast_2d(row), event, job_class)
            o = np.atleast_2d(o)
            if o.size == 0:
                continue
            before = orbit_size(sn, ind, row, info) if job_class == info['cls'] else 0
            for i in range(o.shape[0]):
                new = o[i].copy()
                if job_class == info['cls'] and orbit_size(sn, ind, new, info) > before:
                    new[n - M] += 1   # the arrival found every server busy: level 0
                add(new, np.ravel(rt)[min(i, np.size(rt) - 1)], np.ravel(pr)[min(i, np.size(pr) - 1)],
                    np.atleast_2d(st)[min(i, np.atleast_2d(st).shape[0] - 1)])
            continue
        # RETRY of the retrial class
        if job_class != info['cls']:
            continue
        blk = row[n - M:]
        orbit = float(blk.sum())
        if orbit <= 0:
            continue
        o, rt, pr, st, _ = inner(np.atleast_2d(row), event, job_class)
        o = np.atleast_2d(o)
        rt = np.ravel(rt)
        succeeded = o.size > 0 and _server_free(sn, ind, row, info)
        if succeeded:
            # the ordinary retry fired the whole orbit at orbit * mu; split it
            # over the levels by their share of the orbit
            for i in range(o.shape[0]):
                for a in range(M):
                    if blk[a] <= 0:
                        continue
                    new = o[i].copy()
                    new[n - M + a] -= 1
                    add(new, float(rt[min(i, rt.size - 1)]) * blk[a] / orbit, 1.0,
                        np.atleast_2d(st)[min(i, np.atleast_2d(st).shape[0] - 1)])
            continue
        # every server busy: each level-a job fails at its own rate
        for a in range(M):
            if blk[a] <= 0:
                continue
            new = row.copy()
            new[n - M + a] -= 1
            if a + 1 < M:
                new[n - M + a + 1] += 1
            else:
                new = _drop_orbit_job(sn, ind, new, info)
            add(new, blk[a] * info['mu'], 1.0, None)
    if not rows_out:
        return np.zeros((0, 0)), np.zeros((0, 1)), np.zeros((0, 1)), np.zeros((0, R)), np.zeros((0, R))
    k = len(rows_out)
    return (np.array(rows_out), np.array(rates, dtype=float).reshape(-1, 1),
            np.array(probs, dtype=float).reshape(-1, 1), np.array(starts), np.zeros((k, R)))


def _server_free(sn, ind, row, info):
    from .marginal import toMarginal
    ni, _, sir, _ = toMarginal(sn, ind, np.atleast_2d(row))
    S = float(np.asarray(sn.nservers).ravel()[info['ist']])
    return float(np.sum(sir[0])) < S


def _drop_orbit_job(sn, ind, row, info):
    """Remove one orbiting job of the retrial class from the buffer (it is lost)."""
    ist = info['ist']
    V = int(np.sum(sn.nvars[ind]))
    sumK = int(np.sum(np.asarray(sn.phasessz[ist], dtype=int)))
    nbuf = len(row) - sumK - V
    buf = row[:nbuf]
    slots = np.flatnonzero(np.round(buf) == info['cls'] + 1)
    if slots.size == 0:
        # per-class count buffer
        new = row.copy()
        new[info['cls']] -= 1
        return new
    s = int(slots[0])
    new = row.copy()
    new[:nbuf] = np.concatenate([[0.0], np.delete(buf, s)])
    return new
