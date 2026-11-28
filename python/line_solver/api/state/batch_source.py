"""Batch emissions of a Source whose class arrives by a BMAP.

A BMAP stream is ``(D0, D1, D_1, ..., D_B)`` (``sn.proc`` layout, with
``D1 = sum_b D_b``): from modulating phase ``k`` the Source emits a batch of
``b`` jobs and moves to phase ``j`` at rate ``D_b[k, j]``. The ordinary Source
departure of ``after_event_station`` reads the aggregate ``D1`` and so emits
one job per epoch; the CTMC generator calls :func:`source_batch_departures`
instead and routes the ``b`` jobs itself (``_batch_arrival_arcs`` in the CTMC
handler), each independently along the Source's routing row.

The Source row is ``[buf | srv | var]`` as at any station, with the class's
modulating phase held as one token in its block of ``srv``.
"""

import numpy as np

from ...constants import ProcessType


def is_bmap_source_class(sn, ist, job_class):
    """True when station ``ist`` is a Source whose class ``job_class`` arrives by a BMAP."""
    procid = getattr(sn, 'procid', None)
    if procid is None or ist < 0:
        return False
    pid = np.asarray(procid, dtype=object)
    if ist >= pid.shape[0] or job_class >= pid.shape[1]:
        return False
    return pid[ist, job_class] == ProcessType.BMAP


def source_batch_departures(sn, ind, row, job_class):
    """Successor rows of a BMAP Source emission, one per (batch size, entry phase).

    Args:
        sn: NetworkStruct
        ind: node index of the Source
        row: the Source's state row (1-D)
        job_class: the BMAP class

    Returns:
        list of ``(new_row, rate, b)``: the Source row after the emission, the
        rate ``D_b[k, j]`` of moving from the current phase ``k`` to ``j`` with a
        batch of ``b`` jobs, and ``b``.
    """
    ist = int(sn.nodeToStation[ind])
    K = np.asarray(sn.phasessz[ist], dtype=int).ravel()
    Ks = np.asarray(sn.phaseshift[ist], dtype=int).ravel()
    V = int(np.sum(sn.nvars[ind])) if getattr(sn, 'nvars', None) is not None else 0
    row = np.asarray(row, dtype=float).ravel()
    srv_start = row.size - int(np.sum(K)) - V
    proc = sn.proc[ist][job_class]
    D = [np.atleast_2d(np.asarray(m, dtype=float)) for m in proc]
    blocks = D[2:]
    out = []
    for k in range(int(K[job_class])):
        col = srv_start + int(Ks[job_class]) + k
        if row[col] <= 0:
            continue
        for b, Db in enumerate(blocks, start=1):
            for j in range(int(K[job_class])):
                rate = float(Db[k, j])
                if rate <= 0:
                    continue
                new = row.copy()
                new[col] -= 1
                new[srv_start + int(Ks[job_class]) + j] += 1
                out.append((new, rate, b))
    return out


def multinomial_allocations(b, probs):
    """Allocations of ``b`` independent jobs over destinations with ``probs``.

    Yields ``(counts, probability)`` for every vector of nonnegative counts
    summing to ``b``, with the multinomial probability of that allocation.
    """
    from math import factorial
    n = len(probs)

    def rec(i, left):
        if i == n - 1:
            yield (left,)
            return
        for c in range(left, -1, -1):
            for rest in rec(i + 1, left - c):
                yield (c,) + rest

    if n == 0:
        return
    for counts in rec(0, b):
        p = float(factorial(b))
        for c, q in zip(counts, probs):
            p *= (q ** c) / factorial(c)
        if p > 0:
            yield counts, p
