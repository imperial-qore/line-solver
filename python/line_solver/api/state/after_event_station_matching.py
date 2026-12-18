"""
Event handler for a Matching (SchedStrategy.FCFM) station.

State layout (marginal._matching_space): the ordered word of waiting jobs,
oldest first, as (class, patience phase) pairs (1-based), zero-padded to the
capacity W, followed by the V routing variables:
    [c_1 k_1 ... c_W k_W | vars(V)].
The waiting classes always form an independent set of the compatibility graph
G = sn.nodeparam[ind]['compatibility'].

- ARV (passive): a class-r arrival is matched with the OLDEST waiting job of a
  class s with G[r, s], which is removed from the word; the arrival never
  enters. Both leave at once, in a single transition, so no vanishing state is
  created. With no compatible job waiting the arrival is appended in a patience
  phase drawn from the initial vector of its patience law, or lost when the
  word already holds W jobs.
- PHASE: a waiting class-r job moves between the transient phases of its
  phase-type patience (D0 off-diagonal).
- RENEGE: a waiting class-r job in phase k abandons at rate D1[k, :].sum().
- DEP: none. Matched jobs leave inside the ARV transition; their throughput is
  recovered from the stationary distribution by matching_tput.

Port of matlab/src/lang/+State/afterEventStationMatching.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import numpy as np

from ...constants import EventType


def _has_patience(sn, ist, r) -> bool:
    from ...lang.base import ImpatienceType
    ic = getattr(sn, 'impatienceClass', None)
    return ic is not None and int(ic[ist, r]) == int(ImpatienceType.RENEGING)


def _patience_proc(sn, ist, r):
    proc = sn.impatienceProc[ist][r]
    if proc is None:
        raise ValueError('A Matching node supports only Markovian (phase-type) patience distributions.')
    return np.asarray(proc[0], dtype=float), np.asarray(proc[1], dtype=float)


def _entry(sn, ist, r):
    """Initial patience phases (1-based) of a new class-r job and their probabilities."""
    if not _has_patience(sn, ist, r):
        return [1], [1.0]
    from ..mam.map_analysis import map_pie
    D0, D1 = _patience_proc(sn, ist, r)
    alpha = np.asarray(map_pie(D0, D1), dtype=float).ravel()
    ph = [k for k in range(alpha.size) if alpha[k] > 0]
    tot = float(np.sum(alpha[ph]))
    return [k + 1 for k in ph], [float(alpha[k]) / tot for k in ph]


def _pack(w, W2):
    flat = [x for pair in w for x in pair]
    return flat + [0] * (W2 - len(flat))


def matching_tput(sn, ist, space, prob):
    """Per-class rates at Matching station ist from the probabilities prob of
    the local states space (rows [c_1 k_1 ... c_W k_W ...], 1-based classes):
    (X, acc, reneg) = matched departure rate, accepted arrival rate, reneging
    rate. The arrival rate is the Source rate. Port of MATLAB
    solver_ctmc_matching_tput.m."""
    from ..sn.network_struct import NodeType
    R = int(sn.nclasses)
    ind = int(sn.stationToNode[ist])
    G = np.asarray(sn.nodeparam[ind]['compatibility'], dtype=bool)
    src = None
    for i in range(sn.nstations):
        if int(sn.nodetype[int(sn.stationToNode[i])]) == int(NodeType.SOURCE):
            src = i
            break
    lam = np.array(sn.rates[src, :], dtype=float) if src is not None else np.zeros(R)
    lam[~np.isfinite(lam)] = 0.0
    cap = float(sn.cap[ist])
    W = int(cap) if np.isfinite(cap) else 1
    has_pat = [_has_patience(sn, ist, r) for r in range(R)]
    X = np.zeros(R)
    acc = np.zeros(R)
    reneg = np.zeros(R)
    space = np.atleast_2d(np.asarray(space, dtype=float))
    prob = np.asarray(prob, dtype=float).ravel()
    for s in range(space.shape[0]):
        p = prob[s]
        if p <= 0:
            continue
        cols = space[s, :2 * W]
        w = [(int(cols[2 * q]), int(cols[2 * q + 1])) for q in range(W) if cols[2 * q] > 0]
        m = len(w)
        for r in range(R):
            if lam[r] <= 0:
                continue
            nb = next((q for q in range(m) if G[r, w[q][0] - 1]), None)
            if nb is not None:
                X[r] += p * lam[r]
                X[w[nb][0] - 1] += p * lam[r]
                acc[r] += p * lam[r]
            elif m < cap:
                acc[r] += p * lam[r]
        for c, k in w:
            if has_pat[c - 1]:
                _, D1 = _patience_proc(sn, ist, c - 1)
                reneg[c - 1] += p * float(np.sum(D1[k - 1, :]))
    return X, acc, reneg


def after_event_station_matching(sn, ind, ist, inspace, event, job_class, R, V,
                                 is_simulation=False):
    """Successor states of a Matching station; returns the 5-tuple
    (outspace, outrate, outprob, outstart, outpreempt) of after_event."""
    inspace = np.atleast_2d(np.asarray(inspace, dtype=float))
    cap = float(sn.cap[ist])
    if not np.isfinite(cap):
        raise ValueError('A Matching node requires a finite capacity (set_cap) for state-space generation.')
    G = np.asarray(sn.nodeparam[ind]['compatibility'], dtype=bool)
    n_cols = inspace.shape[1]
    W2 = n_cols - V
    r = int(job_class)

    out_space, out_rate, out_prob = [], [], []
    for row in range(inspace.shape[0]):
        cols = inspace[row, :W2]
        varrow = list(inspace[row, W2:])
        w = [(int(cols[2 * q]), int(cols[2 * q + 1])) for q in range(W2 // 2) if cols[2 * q] > 0]
        m = len(w)
        if event == EventType.ARV:
            nb = next((q for q in range(m) if G[r, w[q][0] - 1]), None)
            if nb is not None:
                neww = w[:nb] + w[nb + 1:]
                out_space.append(_pack(neww, W2) + varrow)
                out_rate.append(-1.0)
                out_prob.append(1.0)
            elif m < cap:
                ph, pr = _entry(sn, ist, r)
                for k, pk in zip(ph, pr):
                    out_space.append(_pack(w + [(r + 1, k)], W2) + varrow)
                    out_rate.append(-1.0)
                    out_prob.append(pk)
        elif event == EventType.PHASE:
            if not _has_patience(sn, ist, r):
                continue
            D0, _ = _patience_proc(sn, ist, r)
            for p in range(m):
                if w[p][0] != r + 1:
                    continue
                k = w[p][1] - 1
                for j in range(D0.shape[1]):
                    if j == k or D0[k, j] <= 0:
                        continue
                    neww = list(w)
                    neww[p] = (r + 1, j + 1)
                    out_space.append(_pack(neww, W2) + varrow)
                    out_rate.append(float(D0[k, j]))
                    out_prob.append(1.0)
        elif event == EventType.RENEGE:
            if not _has_patience(sn, ist, r):
                continue
            _, D1 = _patience_proc(sn, ist, r)
            for p in range(m):
                if w[p][0] != r + 1:
                    continue
                a = float(np.sum(D1[w[p][1] - 1, :]))
                if a <= 0:
                    continue
                neww = w[:p] + w[p + 1:]
                out_space.append(_pack(neww, W2) + varrow)
                out_rate.append(a)
                out_prob.append(1.0)

    if not out_space:
        return (np.zeros((0, n_cols)), np.zeros((0, 1)), np.zeros((0, 1)),
                np.zeros((0, R)), np.zeros((0, R)))
    outspace = np.array(out_space, dtype=float)
    outrate = np.array(out_rate, dtype=float).reshape(-1, 1)
    outprob = np.array(out_prob, dtype=float).reshape(-1, 1)
    if is_simulation and outspace.shape[0] > 1:
        if event == EventType.ARV:
            cum = np.cumsum(outprob.ravel()) / float(np.sum(outprob))
            idx = min(int(np.searchsorted(cum, np.random.rand())), outspace.shape[0] - 1)
            outrate = np.array([[-1.0]])
        else:
            tot = float(np.sum(outrate))
            cum = np.cumsum(outrate.ravel()) / tot
            idx = min(int(np.searchsorted(cum, np.random.rand())), outspace.shape[0] - 1)
            outrate = np.array([[tot]])
        outspace = outspace[idx:idx + 1]
        outprob = np.ones((1, 1))
    n = outspace.shape[0]
    return outspace, outrate, outprob, np.zeros((n, R)), np.zeros((n, R))
