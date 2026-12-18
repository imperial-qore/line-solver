"""
Mean-preserving entry prior of a discrete (CTMC) stage under the SolverENV mean-field coupling.

Twin of MATLAB SolverENV.dependentRoundingPrior / SolverENV.mixTran_ (owner decision 2026-12-06): a discrete stage
cannot start from the fractional entry marginal the coupling hands it, so it starts from a prior over lattice states
whose mean IS that marginal, and its transient is the prior mixture of the transients from those states (a CTMC
transient is linear in its initial law).
"""

import copy

import numpy as np

from line_solver.api.io.errors import make_line_error


def dependent_rounding_prior(Q, sn):
    """(states, probs): SYSTEMATIC DEPENDENT ROUNDING of the station x class marginal Q.

    Madow (Ann. Math. Stat. 20, 1949); the systematic member of the dependent-rounding family of Srinivasan
    (FOCS 2001). Within each chain the cells are laid out station-major, class-minor, as
    roundMarginalPreservingChains lays them out; their fractional parts f are cumulated into S_k, and cell k is
    rounded up iff an integer lies in (S_{k-1}-U, S_k-U] for ONE uniform U shared by all chains. The prior is the
    exact law of the resulting state, enumerated over the intervals between the breakpoints frac(S_k): nothing is
    sampled and nothing needs a seed. E[n(i,r)] = Q(i,r) for every cell, and a closed chain holds exactly its
    population in every state.
    """
    Q = np.maximum(np.asarray(Q, dtype=float), 0.0)
    M, K = Q.shape
    F = np.floor(Q)
    f = Q - F
    chains = np.atleast_2d(np.asarray(sn.chains, dtype=float))
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    nch = int(sn.nchains)
    cells = [None] * nch
    cums = [None] * nch
    targets = [None] * nch
    bps = [0.0, 1.0]
    for c in range(nch):
        cls = [k for k in np.where(chains[c, :] > 0)[0] if k < K]
        if not cls:
            continue
        lin = [(i, k) for i in range(M) for k in cls]
        fc = np.array([f[i, k] for (i, k) in lin])
        N = float(sum(njobs[k] for k in cls))
        if np.isfinite(N):
            # The entry marginal is a mixture of transient means, so its chain total carries the integrator's
            # drift; the fractional parts are rescaled onto the integer residual the chain must hold.
            target = int(round(N - sum(F[i, k] for (i, k) in lin)))
            s = float(np.sum(fc))
            if target < 0 or target > len(fc) or (s <= 0 and target > 0):
                raise make_line_error(
                    'SolverENV: the entry marginal of chain %d holds %g jobs and cannot be placed on a lattice '
                    'state of population %g.' % (c + 1, float(sum(Q[i, k] for (i, k) in lin)), N),
                    'LINE:internal:Invariant')
            if s > 0:
                fc = np.minimum(fc * (target / s), 1.0)
            targets[c] = target
        S = np.cumsum(fc)
        cells[c] = lin
        cums[c] = S
        bps.extend((S - np.floor(S)).tolist())
    bps = np.unique(np.clip(np.asarray(bps, dtype=float), 0.0, 1.0))
    states = []
    probs = []
    for m in range(len(bps) - 1):
        length = float(bps[m + 1] - bps[m])
        if length <= 1e-9:
            continue  # a breakpoint split by rounding noise
        U = 0.5 * (bps[m] + bps[m + 1])
        n = F.copy()
        for c in range(nch):
            if cells[c] is None:
                continue
            S = cums[c]
            Sprev = np.concatenate(([0.0], S[:-1]))
            up = np.ceil(S - U) - np.ceil(Sprev - U)
            for j, (i, k) in enumerate(cells[c]):
                n[i, k] += up[j]
            if targets[c] is not None and int(round(np.sum(up))) != targets[c]:
                raise make_line_error(
                    'SolverENV: dependent rounding lost the population of chain %d.' % (c + 1),
                    'LINE:internal:Invariant')
        states.append(n)
        probs.append(length)
    probs = np.asarray(probs, dtype=float)
    probs = probs / np.sum(probs)
    return states, probs


def _series(x):
    if x is None:
        return None, None
    if isinstance(x, dict):
        t = x.get('t')
        m = x.get('metric')
    else:
        t = getattr(x, 't', None)
        m = getattr(x, 'metric', None)
    if t is None or m is None or len(t) == 0:
        return None, None
    return np.asarray(t, dtype=float).ravel(), np.asarray(m, dtype=float).ravel()


def mix_tran(Xs, probs):
    """Prior-weighted mixture of transient metric tables (lists of lists of cells, as getTranAvg returns them) on
    the union of their time grids. A cell that some solve carries no trajectory for is left as the first solve
    returned it (MATLAB SolverENV.mixTran_)."""
    X0 = Xs[0]
    out = []
    for i in range(len(X0)):
        row = []
        for r in range(len(X0[i])):
            series = [_series(X[i][r]) for X in Xs]
            if any(t is None for (t, _) in series):
                row.append(X0[i][r])
                continue
            tu = np.unique(np.concatenate([t for (t, _) in series]))
            v = np.zeros(len(tu))
            for (t, m), p in zip(series, probs):
                t, iu = np.unique(t, return_index=True)
                m = m[iu]
                if len(t) == 1:
                    vs = np.full(len(tu), m[0])
                else:
                    # beyond a grid's last instant its trajectory is held
                    vs = np.interp(np.clip(tu, t[0], t[-1]), t, m)
                v = v + p * vs
            cell = copy.copy(X0[i][r])
            if isinstance(cell, dict):
                cell = dict(cell)
                cell['t'] = tu
                cell['metric'] = v
            else:
                cell.t = tu
                cell.metric = v
            row.append(cell)
        out.append(row)
    return out
